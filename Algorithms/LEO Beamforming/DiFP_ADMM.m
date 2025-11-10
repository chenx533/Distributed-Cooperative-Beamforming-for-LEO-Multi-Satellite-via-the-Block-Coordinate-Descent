function [W,obj] = DiFP_ADMM(prm,hl,hg,NameValue)
%DiFP_ADMM - 采用分布式分式规划框架和ADMM算法实现分布式波束成形权值计算和干扰规避
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束和功率约束的频谱效率最大化问题
%   
%   语法
%     [W,obj] = DiFP_ADMM(prm,hl,hg)
%   
%   输入参数
%     prm - 系统参数配置
%       结构体
%
%   输出参数
%     W - 数字预编码权值
%       复数 Nt×M 矩阵
%
%   See also CFP_ADMM, DIFP_NOSIA, CFP_NOSIA, NCFP_ADMM, NCFP_NOSIA

    arguments
        prm struct
        hl (:,:,:) double
        hg (:,:,:) double
        NameValue.IIRecoder logical = false
        NameValue.iCSIeval logical = false
        NameValue.loop {mustBeMember(NameValue.loop,["Threshold","MaxIteration"])} = "MaxIteration"
        NameValue.thEnlarge double = 1
        % NameValue.iCSI (:,:,:) double
    end
    % ============================参数提取==================================
    [Nt,Nlu,Nsat] = size(hl);                   % 提取天线数/卫星数/LEO用户数
    Ngu = size(hg,2);                           % 提取GEO用户数
    
    Pmax = prm.leoPt;                           % LEO卫星功率上限
    snrdb = prm.leosnr;                         % 提取LEO系统SNR
    varrho = prm.HlgErrVar;                     % 提取Hlg的误差水平
    tau = prm.leoPnVar;                         % 提取相位噪声方差
    pn = prm.leoPN;                           % 提取相位噪声
    siath = prm.siaTh*NameValue.thEnlarge;                          % 提取干扰规避阈值
    IIRecoder = NameValue.IIRecoder;
    if NameValue.loop == "Threshold"
        maxIter = 35;
    else
        maxIter = prm.iterNumDiFP;
    end

    % ========================初始化&预计算所需变量===========================
    omega = exp(-tau/2);
    iCSI = hl.*exp(1i*pn*randn(size(hl)));                        % 用于计算瞬时速率的真实瞬时CSI
                
    % 噪声、干扰阈值和功率上限              
    sigma2 = (db2pow(snrdb))^(-1);                                  % 提取噪声并转为线性记法
    th = [(siath/Nsat)*ones(Ngu,1);Pmax];                           % LEO对GEO干扰阈值上限为0.01，功率上限Pmax=Nlu
                        
    % LEO-LEO信道预处理                  
    hres = reshape(hl,[Nt,1,Nlu,Nsat]);                             % 重排LEO信道
    hresH = pagectranspose(hres);                                   % 计算hres的共轭
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);                    % 计算相位噪声二阶矩阵
    Hl = pagemtimes(hres,hresH).*repmat(A,[1,1,Nlu,Nsat]);          % 计算LEO信道的二阶统计信息

    % 预编码初始化
    W = rand(Nt,Nlu)+1i*rand(Nt,Nlu);                               % 初始化预编码矩阵W
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);                         % 对初始W进行功率缩放

    % ========================初始计算全局变量gamma, Y=======================
   
    % 局部节点上传压缩信息φ
    HW = pagemtimes(pagectranspose(omega*hl),W);
    varphi = zeros(Nsat,Nlu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));
    end
    % 局部节点上传压缩信息ψ
    vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
    vecHl = pagetranspose(reshape(pagetranspose(Hl),[Nt^2,Nlu,Nsat]));
    psi = reshape(real(pagemtimes(vecHl,vecW)),[Nlu,Nsat]).';
    
    % 全局变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
    R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
    obj = R;                                                        % 外层迭代记录变量
    
    % ============================FP迭代更新================================
    R0 = -0.5;        
    for t = 1:maxIter
        R0 = R;                                                   % 更新上一次迭代的频谱效率R0
        % ------------分布式更新局部变量-----------
        parfor c = 1:Nsat     
            hc = omega*hl(:,:,c);                                   % 提取卫星c信道的一阶统计信息
            Hc = Hl(:,:,:,c);                                       % 提取卫星c信道的二阶统计信息
            yc = Y(c,:).';
            alpha = vec(sqrt(1+gamma).*yc'.*(omega*hc));            % 获取卫星c的目标函数参数α
            Omega = kron(sparse(eye(Nlu)),real(sum(reshape(vecnorm(Y).^2,[1,1,Nlu]).*Hc,3)));   % 获取卫星c的目标函数参数Ω

            % 通过ADMM方法求解多约束凸QCQP问题
            [wc,obj_] = ADMM(Omega,alpha,hg(:,:,c),varrho,th);      % 卫星c的预编码器（向量形式）
            if IIRecoder && t == 2 && c == 1
                s = struct("obj_",obj_);
                save("Results/temp_t_2.mat","-fromstruct",s);
            end
            W(:,:,c) = reshape(wc,[Nt,Nlu]);                        % 向量形式转换为矩阵形式

            % 局部节点上传压缩信息φ
            HW(:,:,c) = hc'*W(:,:,c);
            varphi(c,:) = diag(HW(:,:,c));
        end
        % 局部节点上传压缩信息ψ
        vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
        vecHl = pagetranspose(reshape(pagetranspose(Hl),[Nt^2,Nlu,Nsat]));
        psi = reshape(real(pagemtimes(vecHl,vecW)),[Nlu,Nsat]).';
        
        % ---------------更新全局变量--------------
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
        R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
        if NameValue.iCSIeval; obj = [obj,getLeoRate(iCSI,W,snrdb)]; end
        if NameValue.loop == "Threshold" && (R-R0) < 0.7
            break
        end
    end
    disp(['DiFP_ADMM: R = ',num2str(R),' bps/Hz']);
    % disp(['Iteration:',num2str(t)]);
    % =====================================================================
end

%% 通过ADMM方法求解多约束凸QCQP问题
function [x,obj_] = ADMM(A0,b0,h,varrho,t)
    rho = 0.02;                     % 惩罚因子，ρ越小越趋于目标的最小化；ρ越大越趋于共识变量一致性的满足
    N = length(b0);                 % 提取优化变量x的维度
    [~,m] = size(h);                % 提取干扰规避约束数量
    M = m + 1;                      % 总的约束数量需增加1（功率约束）
    I = speye(N);                   % 创建与A0维度相同的单位稀疏矩阵

    % 初始化z和u
    z = zeros(N,1,M);               % 初始化z为全零
    u = zeros(N,1,M);               % 初始化u为全零
    iter = 0;                       % 初始迭代下标为0
    obj_ = [];
    while (1)
        %------------------变量更新------------------
        % 更新 x
        x = (A0 + M*rho*I)\(b0 + rho*sum(z+u,3));
        % 更新 z
        for i = 1:m
            zeta = x - u(:,:,i);                    % 计算ζ
            z(:,:,i) = QCQP_1(zeta,h(:,i),varrho,t(i));    % 根据QCQP-1程序计算z
        end
        zeta = x - u(:,:,M);                        % 计算ζ
        z(:,:,M) = sqrt(t(end))*zeta/norm(zeta);    % 功率约束的z单独处理
        % 更新 u
        u = u + z - x;
        %-----------------迭代停止条件----------------
        if (norm(sum(z-x,3))<1e-2) || (iter>600)    % 若z和x达到共识或迭代次数超过上限floor(1.55^out_iter)+50    3*out_iter.^2+50
            break;                  % 跳出ADMM迭代
        end
        iter = iter + 1;            % 迭代次数加1
        obj_ = [obj_,norm(sum(z-x,3))];
    end
end

%% 通过KKT条件求解干扰规避的QCQP-1子问题
function z = QCQP_1(zeta,h,varrho,c)
    n = length(h);                  % 提取h的维度，对应每个分块子阵的维度
    lambda = norm(h)^2;             % 计算hh'的最大特征值λ
    ZETA = reshape(zeta,n,[]);      
    chi = h'*ZETA;                  % 计算χ
    chi_norm = norm(chi)^2;         % 计算χ的范数
    if (chi_norm) <= c              % 检查zeta是否能满足干扰阈值约束
        z = zeta;                   % 若是，则以zeta为解
    else
        %mu = (sqrt(chi_norm/c)-1)/lambda;    % 计算拉格朗日乘子μ
        c1 = (1+varrho/lambda)*chi_norm;
        c2 = varrho*(norm(ZETA,'fro')^2-chi_norm/lambda);
        findmu = @(mu) c1/(1+mu*(lambda+varrho))^2 + c2/(1+mu*varrho)^2 - c;
        mu = fzero(findmu,0);
        z = vec(ZETA-h*chi/(varrho+lambda+1/mu))/(1+mu*varrho);              % 否则计算满足干扰阈值约束的最优解
    end
end