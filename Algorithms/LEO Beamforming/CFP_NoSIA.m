function W = CFP_NoSIA(prm,hl)
    % ========================参数提取和预处理===============================
    Nt = prm.nTxRFchains;           % 提取天线数
    Nsat = prm.nSatellites;         % 提取卫星数
    Nu = prm.nLEOUser;             % 提取LEO用户数
    sigma2 = (db2pow(prm.snr))^(-1);                  % 提取噪声并转为线性记法
    Pmax = Nsat*Nu;
    tau = prm.sigmaPhaseNoise2;     % 提取相位噪声
    omega = exp(-prm.sigmaPhaseNoise2/2);
        
    % LEO-LEO信道预处理  
    hres = reshape(hl,[Nt,1,Nu,Nsat]);             % 重排LEO信道
    hresH = pagectranspose(hres);                   % 计算hres的共轭
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);    % 计算相位噪声二阶矩阵
    H = pagemtimes(hres,hresH).*repmat(A,[1,1,Nu,Nsat]);         % 计算LEO信道的二阶统计信息

    % ===================初始化变量W0和全局变量gamma, Y======================
    W = rand(Nt,Nu)+1i*rand(Nt,Nu);               % 初始化预编码矩阵W
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);         % 对初始W进行功率缩放
    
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
    while (R-R0) > 0.5          
        R0 = R;                                     % 更新上一次迭代的频谱效率R0
        Omega = [];
        alpha = [];
        for c = 1:Nsat
            hc = omega*hl(:,:,c);                         % 提取卫星c信道的一阶统计信息
            Hc = H(:,:,:,c);                       % 提取卫星c信道的二阶统计信息
            yc = Y(c,:).';
            Omega = blkdiag(Omega,kron(sparse(eye(Nu)),real(sum(reshape(vecnorm(Y).^2,[1,1,Nu]).*Hc,3))));
            alpha = [alpha ; vec(sqrt(1+gamma).*yc'.*hc)];
        end
        w = Lagrange_dual(Omega,alpha,Pmax);    % hg的维度为Nt×Ngu×Nsat，输出w的维度为(Nt Nlu Nsat)×1
        W = reshape(w,[Nt,Nu,Nsat]);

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
    end
    % disp(['CFP_NoSIA: R = ',num2str(R),' bps/Hz']);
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