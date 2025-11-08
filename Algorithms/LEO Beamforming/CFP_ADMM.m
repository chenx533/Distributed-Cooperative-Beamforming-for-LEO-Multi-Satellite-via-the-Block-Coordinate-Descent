function W = CFP_ADMM(prm,hl,hg,NameValue)
%CFP_ADMM - 采用集中式分式规划框架和ADMM算法实现分布式波束成形权值计算和干扰规避
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束和功率约束的频谱效率最大化问题
%   
%   语法
%     [W,obj] = CFP_ADMM(prm,hl,hg)
%   
%   输入参数
%     prm - 系统参数配置
%       结构体
%
%   输出参数
%     W - 数字预编码权值
%       复数 Nt×M 矩阵
%
%   See also DIFP_ADMM, DIFP_NOSIA, CFP_NOSIA, NCFP_ADMM, NCFP_NOSIA

    arguments
        prm struct
        hl (:,:,:) double
        hg (:,:,:) double
        NameValue.loop {mustBeMember(NameValue.loop,["Threshold","MaxIteration"])} = "MaxIteration"
    end
    % ========================参数提取和预处理===============================
    [Nt,Nlu,Nsat] = size(hl);                   % 提取天线数/卫星数/LEO用户数
    Ngu = size(hg,2);                           % 提取GEO用户数

    Pmax = prm.leoPt;
    snrdb = prm.leosnr;                         % 提取LEO系统SNR
    tau = prm.leoPnVar;                         % 提取相位噪声方差
    siath = prm.siaTh;                          % 提取干扰规避阈值
    if NameValue.loop == "Threshold"
        maxIter = 35;
    else
        maxIter = prm.iterNumDiFP;
    end

    % ========================初始化&预计算所需变量===========================
    rho = 0.1;                                  % ADMM惩罚参数
    omega = exp(-tau/2);

    % 噪声、干扰阈值和功率上限
    sigma2 = (db2pow(snrdb))^(-1);                  % 提取噪声并转为线性记法
    th = [siath*ones(Ngu,1);Pmax];                     % LEO对GEO干扰阈值上限为0.01，功率上限Pmax=Nlu
        
    % LEO-LEO信道预处理  
    hres = reshape(hl,[Nt,1,Nlu,Nsat]);             % 重排LEO信道
    hresH = pagectranspose(hres);                   % 计算hres的共轭
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);    % 计算相位噪声二阶矩阵
    Hl = pagemtimes(hres,hresH).*repmat(A,[1,1,Nlu,Nsat]);         % 计算LEO信道的二阶统计信息

    % 预编码初始化
    W = rand(Nt,Nlu)+1i*rand(Nt,Nlu);               % 初始化预编码矩阵W
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);         % 对初始W进行功率缩放

    % =======================初始计算全局变量gamma, Y========================

    % 计算信息φ和ψ
    HW = pagemtimes(pagectranspose(omega*hl),W);
    varphi = zeros(Nsat,Nlu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));
    end
    vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
    vecHl = pagetranspose(reshape(pagetranspose(Hl),[Nt^2,Nlu,Nsat]));
    psi = reshape(real(pagemtimes(vecHl,vecW)),[Nlu,Nsat]).';
    
    % 外层迭代变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
    R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
    
    % ============================FP迭代更新================================
    R0 = -0.5;        
    for t = 1:maxIter       
        R0 = R;                                     % 更新上一次迭代的频谱效率R0
        Omega = [];
        alpha = [];
        for c = 1:Nsat
            hc = omega*hl(:,:,c);                   % 提取卫星c信道的一阶统计信息
            Hc = Hl(:,:,:,c);                       % 提取卫星c信道的二阶统计信息
            yc = Y(c,:).';
            Omega = blkdiag(Omega,kron(sparse(eye(Nlu)),(real(sum(reshape(vecnorm(Y).^2,[1,1,Nlu]).*Hc,3))+(Ngu+1)*rho*eye(Nt))^(-1)));
            alpha = [alpha ; vec(sqrt(1+gamma).*yc'.*hc)];
        end
        w = ADMM(Omega,alpha,hg,th,rho);    % hg的维度为Nt×Ngu×Nsat，输出w的维度为(Nt Nlu Nsat)×1
        W = reshape(w,[Nt,Nlu,Nsat]);

        % 更新信息φ和ψ
        HW = pagemtimes(pagectranspose(omega*hl),W);
        for c = 1:Nsat
            varphi(c,:) = diag(HW(:,:,c));
        end
        vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
        vecHl = pagetranspose(reshape(pagetranspose(Hl),[Nt^2,Nlu,Nsat]));
        psi = reshape(real(pagemtimes(vecHl,vecW)),[Nlu,Nsat]).';
        
        % ----------------更新变量Y和γ----------------
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
        R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
        if NameValue.loop == "Threshold" && (R-R0) < 0.7
            break
        end
    end
    disp(['CFP_ADMM: R = ',num2str(R),' bps/Hz']);
    % =====================================================================
end

%% 通过ADMM方法求解多约束凸QCQP问题
function x = ADMM(A0,b0,h,t,rho)    % h的维度为Nt×Nu×Nsat
    N = length(b0);                 % 提取优化变量x的维度
    [~,m,C] = size(h);              % 提取干扰规避约束数量
    M = m + 1;                      % 总的约束数量需增加1（功率约束）
    I = speye(N);                   % 创建与A0维度相同的单位稀疏矩阵

    % 初始化z和u
    z = zeros(N,1,M);               % 初始化z为全零
    u = zeros(N,1,M);               % 初始化u为全零
    iter = 0;                       % 初始迭代下标为0
    while (1)
        %------------------变量更新------------------
        % 更新 x
        x = A0*(b0 + rho*sum(z+u,3));
        % 更新 z
        for i = 1:m
            zeta = x - u(:,:,i);                        % 计算ζ
            z(:,:,i) = QCQP_1(zeta,h(:,i,:),t(i));      % 根据QCQP-1程序计算z
        end
        zeta = reshape(x - u(:,:,M),[],C);                % 计算ζ
        z(:,:,M) = vec(sqrt(t(end))*zeta./vecnorm(zeta));    % 功率约束的z单独处理
        % zeta = x - u(:,:,M);
        % z(:,:,M) = sqrt(t(end))*zeta/norm(zeta);    % 功率约束的z单独处理
        % 更新 u
        u = u + z - x;
        %-----------------迭代停止条件----------------
        if (norm(sum(z-x,3))<1e-2) || (iter>600)    % 若z和x达到共识或迭代次数超过上限
            break;                  % 跳出ADMM迭代
        end
        iter = iter + 1;            % 迭代次数加1
    end
end

%% 通过KKT条件求解干扰规避的QCQP-1子问题
function z = QCQP_1(zeta,h,c)                   % zeta的维度为(Nt Nlu Nsat)×1，h的维度为Nt×1×Nsat
    [n,~,Nsat] = size(h);                       % 提取h的维度，对应每个分块子阵的维度
    lambda = vec(pagenorm(h).^2);               % 计算hh'的最大特征值λ
    ZETA = reshape(zeta,n,[],Nsat);      
    chi = pagemtimes(pagectranspose(h),ZETA);   % 计算χ
    chi_norm = vec(pagenorm(chi).^2);           % 计算χ的范数
    if (sum(chi_norm)) <= c                     % 检查zeta是否能满足干扰阈值约束
        z = zeta;                               % 若是，则以zeta为解
    else
        %mu = (sqrt(sum(chi_norm)/c)-1)/lambda;         % LEO-GEO信道范数恒为1时，计算拉格朗日乘子μ的过程可简化
        func = @(u) ((1+u*lambda).^(-2)).'*chi_norm - c;
        mu = fzero(func,0);
        z = vec(ZETA-mu./(1+mu*reshape(lambda,[1,1,Nsat])).*pagemtimes(h,chi));              % 否则计算满足干扰阈值约束的最优解
    end
end