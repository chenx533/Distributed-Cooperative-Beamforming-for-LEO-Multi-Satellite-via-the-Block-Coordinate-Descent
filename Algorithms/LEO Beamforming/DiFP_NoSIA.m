function [W,obj] = DiFP_NoSIA(prm,h)
    % ========================参数提取和预处理===============================
    [Nt,Nu,Nsat] = size(h);
    % Nt = prm.nTxRFchains;                           % 提取天线数
    % Nsat = prm.nSatellites;                         % 提取卫星数
    % Nu = prm.nLEOUser;                              % 提取LEO用户数
    sigma2 = (db2pow(prm.snr))^(-1);                % 提取噪声并转为线性记法
    Pmax = 1*Nu;                                    % 设置最大发射功率
    tau = prm.sigmaPhaseNoise2;                     % 提取相位噪声
    omega = exp(-prm.sigmaPhaseNoise2/2);
    iCSI = h.*exp(1i*prm.phaseNoise*randn(size(h)));  % 用于计算瞬时速率的真实瞬时CSI

    % LEO-LEO信道预处理
    hres = reshape(h,[Nt,1,Nu,Nsat]);               % 重排LEO信道
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);    % 计算相位噪声二阶矩阵
    H = pagemtimes(hres,pagectranspose(hres)).*repmat(A,[1,1,Nu,Nsat]);        % 计算LEO信道的二阶统计信息
    I = sparse(eye(Nu));                            % 初始化稀疏单位矩阵

    % ===================初始化变量W0和全局变量gamma, Y======================
    W = rand(Nt,Nu)+1i*rand(Nt,Nu);                 % 初始化预编码矩阵W
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);         % 对初始W进行功率缩放
    
    % 局部节点上传压缩信息
    HW = pagemtimes(pagectranspose(omega*h),W);
    varphi = zeros(Nsat,Nu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));              % 上传φ
    end
    % 局部节点上传压缩信息ψ           %psi = reshape(sum(abs(HW).^2,2),[Nu,Nsat]).';
    vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
    vecHl = pagetranspose(reshape(pagetranspose(H),[Nt^2,Nu,Nsat]));
    psi = reshape(real(pagemtimes(vecHl,vecW)),[Nu,Nsat]).';
    
    % 全局变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
    R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
    obj = R;

    % ============================FP迭代更新================================
    R0 = -0.5;
    t=0;
    %while (R-R0) > 0.2
    for t = 1:prm.iterNumDiFP
        R0 = R;                                      % 更新上一次迭代的频谱效率R0
        % ------------分布式更新局部变量-----------
        parfor c = 1:Nsat
            hc = omega*h(:,:,c);                          % 提取卫星c信道的一阶统计信息
            Hc = H(:,:,:,c);                        % 提取卫星c信道的二阶统计信息
            yc = Y(c,:).';
            alpha = vec(sqrt(1+gamma).*yc'.*hc);    % 获取卫星c的目标函数参数α
            Omega = kron(I,sum(reshape(vecnorm(Y).^2,[1,1,Nu]).*Hc,3));         % 获取卫星c的目标函数参数Ω

            % 通过拉格朗日对偶上升计算QCQP-1问题
            wc = Lagrange_dual(Omega,alpha,Pmax);   % 卫星c的预编码器（向量形式）
            W(:,:,c) = reshape(wc,[Nt,Nu]);         % 向量形式转换为矩阵形式

            % 局部节点上传压缩信息varphi
            HW(:,:,c) = (omega*h(:,:,c))'*W(:,:,c);
            varphi(c,:) = diag(HW(:,:,c));
        end
        % 局部节点上传压缩信息ψ      %psi = reshape(sum(abs(HW).^2,2),[Nu,Nsat]).';
        vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
        vecHl = pagetranspose(reshape(pagetranspose(H),[Nt^2,Nu,Nsat]));
        psi = reshape(real(pagemtimes(vecHl,vecW)),[Nu,Nsat]).';
        
        % ---------------更新全局变量--------------
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) - vecnorm(varphi).^2 + sigma2);    % 根据全局信息计算信干噪比
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;                           % 根据全局信息计算辅助变量Y
        R = sum(log2(1+gamma));                                                     % 根据全局信息计算频谱效率
        obj = [obj,getLeoRate(iCSI,W,prm.snr)];
        t = t + 1;
    end
    % disp(['DiFP_NoSIA: R = ',num2str(R),' bps/Hz']);
    % disp(['Iteration:',num2str(t)]);
    % =====================================================================
end

%% 通过对偶上升法求解功率约束的QCQP-1子问题
function x = Lagrange_dual(A,b,t)
    p = 0;                          % 设置初始区间的左端点
    q = 0.3;                        % 设置初始区间的右端点
    c = (p + q)/2;                  % 拉格朗日乘子，取区间二分点
    interval = q - p;               % 计算区间大小
    I = sparse(eye(size(A)));       % 初始化稀疏单位矩阵
    while (interval > 3e-5)         % 当区间间隔小于阈值，停止迭代
        x = (A + c*I)\b;            % 计算 x
        if norm(x)^2 > t
            p = c;                  % 更新区间左端点
        else
            q = c;                  % 更新区间右端点
        end
        c = (p + q)/2;              % 更新拉格朗日乘子
        interval = q - p;           % 计算区间大小
    end
end