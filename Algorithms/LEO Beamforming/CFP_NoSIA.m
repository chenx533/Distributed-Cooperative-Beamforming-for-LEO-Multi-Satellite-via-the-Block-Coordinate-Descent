function W = CFP_NoSIA(prm,hl,NameValue)
%CFP_NOSIA - 采用分布式分式规划框架和ADMM算法实现分布式波束成形权值计算
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束和功率约束的频谱效率最大化问题
%   
%   语法
%     [W,obj] = CFP_NOSIA(prm,hl)
%   
%   输入参数
%     prm - 系统参数配置
%       结构体
%
%   输出参数
%     W - 数字预编码权值
%       复数 Nt×M 矩阵
%
%   See also CFP_NOSIA, DIFP_ADMM, CFP_ADMM, NCFP_ADMM, NCFP_NOSIA

    arguments
        prm struct
        hl (:,:,:) double
        NameValue.loop {mustBeMember(NameValue.loop,["Threshold","MaxIteration"])} = "MaxIteration"
    end

    % ============================参数提取==================================
    [Nt,Nu,Nsat] = size(hl);                    % 提取天线数/卫星数/LEO用户数

    Pmax = Nu;                      % 提取每卫星的最大发射功率并得到总的最大发射功率
    snrdb = prm.leosnr;                         % 提取LEO系统SNR
    tau = prm.leoPnVar;                         % 提取相位噪声
    if NameValue.loop == "Threshold"
        maxIter = 35;
    else
        maxIter = prm.iterNumDiFP;
    end

    % ========================初始化&预计算所需变量===========================
    sigma2 = (db2pow(snrdb))^(-1);                          % 提取噪声并转为线性记法
    omega = exp(-tau/2);
        
    % LEO-LEO信道预处理  
    hres = reshape(hl,[Nt,1,Nu,Nsat]);                      % 重排LEO信道
    hresH = pagectranspose(hres);                           % 计算hres的共轭
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);            % 计算相位噪声二阶矩阵
    H = pagemtimes(hres,hresH).*repmat(A,[1,1,Nu,Nsat]);    % 计算LEO信道的二阶统计信息

    % 预编码初始化
    W = rand(Nt,Nu)+1i*rand(Nt,Nu);                         % 初始化预编码矩阵W
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);                 % 对初始W进行功率缩放

    % =======================初始计算全局变量gamma, Y========================

    % 计算信息φ和ψ
    HW = pagemtimes(pagectranspose(omega*hl),W);
    varphi = zeros(Nsat,Nu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));
    end
    vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
    vecHl = pagetranspose(reshape(pagetranspose(H),[Nt^2,Nu,Nsat]));
    psi = reshape(real(pagemtimes(vecHl,vecW)),[Nu,Nsat]).';
    
    % 全局变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
    R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
    
    % ============================FP迭代更新================================
    R0 = -0.5;                                      % 初始频谱效率（为了保证初始值与第一轮迭代的差大于阈值，将其设置为负数）
    for t = 1:maxIter
        R0 = R;
        Omega = zeros(Nt,Nt,Nsat);
        alpha = zeros(Nt,Nu,Nsat);
        for c = 1:Nsat
            hc = omega*hl(:,:,c);                   % 提取卫星c信道的一阶统计信息
            Hc = H(:,:,:,c);                        % 提取卫星c信道的二阶统计信息
            yc = Y(c,:).';
            Omega(:,:,c) = sum(reshape(vecnorm(Y).^2,[1,1,Nu]).*Hc,3);
            alpha(:,:,c) = sqrt(1+gamma).*yc'.*hc;
        end
        W = Lagrange_dual(Omega,alpha,Pmax);        % hg的维度为Nt×Ngu×Nsat，输出w的维度为(Nt Nlu Nsat)×1
        % W = reshape(w,[Nt,Nu,Nsat]);

        % 更新信息φ和ψ
        HW = pagemtimes(pagectranspose(omega*hl),W);
        for c = 1:Nsat
            varphi(c,:) = diag(HW(:,:,c));
        end
        vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
        vecHl = pagetranspose(reshape(pagetranspose(H),[Nt^2,Nu,Nsat]));
        psi = reshape(real(pagemtimes(vecHl,vecW)),[Nu,Nsat]).';
        
        % ----------------更新变量Y和γ----------------
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
        R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
        if NameValue.loop  == "Threshold" && (R-R0) < 0.09          
            break
        end
    end
    disp(['CFP_NoSIA: R = ',num2str(R),' bps/Hz']);
    % =====================================================================
end

%% 通过对偶上升法求解功率约束的QCQP问题
function x = Lagrange_dual(A,b,t)
    C = size(A,3);

    x = zeros(size(b));
    I = eye(size(A,1));       % 初始化稀疏单位矩阵

    for i = 1:C
        if (norm(pinv(A(:,:,i))*b(:,:,i),"fro")^2<t)
            x(:,:,i) = pinv(A(:,:,i))*b(:,:,i);
        else
            p = 0;                          % 设置初始区间的左端点
            q = 0.3;                        % 设置初始区间的右端点
            c = (p + q)/2;                  % 拉格朗日乘子，取区间二分点
            interval = q - p;               % 计算区间大小
            while (interval > 3e-5)         % 当区间间隔小于阈值，停止迭代
                x(:,:,i) = (A(:,:,i) + c*I)\b(:,:,i);            % 计算 x
                if norm(x(:,:,i),"fro")^2 > t
                    p = c;                  % 更新区间左端点
                else
                    q = c;                  % 更新区间右端点
                end
                c = (p + q)/2;              % 更新拉格朗日乘子
                interval = q - p;           % 计算区间大小
            end
        end
    end
end