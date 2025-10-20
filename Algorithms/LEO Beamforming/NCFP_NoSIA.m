function W = NCFP_NoSIA(prm,h)
    % ========================参数提取和预处理===============================
    Nt = prm.nTxRFchains;                           % 提取天线数
    Nsat = prm.nSatellites;                         % 提取卫星数
    Nu = prm.nLEOUser;                              % 提取LEO用户数
    sigma2 = (db2pow(prm.snr))^(-1);                % 提取噪声并转为线性记法
    Pmax = 1*Nu;                                    % 设置最大发射功率
    tau = prm.sigmaPhaseNoise2;                     % 提取相位噪声

    % LEO-LEO信道预处理
    hres = reshape(h,[Nt,1,Nu,Nsat]);               % 重排LEO信道
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);    % 计算相位噪声二阶矩阵
    H = pagemtimes(hres,pagectranspose(hres)).*repmat(A,[1,1,Nu,Nsat]);        % 计算LEO信道的二阶统计信息
    S = zeros(size(H));
    for i = 1:Nu
        for j = 1:Nsat
            S(:,:,i,j) = chol(real(H(:,:,i,j)+eps*eye(Nt)));
        end
    end
    I = sparse(eye(Nu));                            % 初始化稀疏单位矩阵

    % ===================初始化变量W0和全局变量gamma, Y======================
    W = rand(Nt,Nu)+1i*rand(Nt,Nu);                 % 初始化预编码矩阵W
    W = repmat(W,[1,1,Nsat]);                       % 对初始W进行功率缩放

    for c = 1:Nsat
        Wc = W(:,:,c);
        Hc = H(:,:,:,c);
        Sc = S(:,:,:,c);
        vecHc = reshape(pagetranspose(Hc),[Nt^2,Nu]).';

        Wcres = reshape(Wc,[Nt,1,Nu]); 
        vecWc = reshape(pagemtimes(Wcres,pagectranspose(Wcres)),[Nt^2,Nu]);
        des = real(diag(vecHc*vecWc));
        vecWcsum = vec(Wc*Wc');
        int = real(vecHc*vecWcsum) - des;
        
        gamma = des./(int + sigma2);
        Y = ((int+des+sigma2).^(-1)).'.*reshape(pagemtimes(Sc,Wcres),[Nt,Nu]);
        R = sum(log2(1+gamma));
        R0 = -0.5;
        while (R-R0) > 0.01
            R0 = R;
            Omega = kron(I,sum(reshape(vecnorm(Y).^2,[1,1,Nu]).*Hc,3));
            alpha = vec(permute(reshape(gamma,[1,1,Nu]).*(pagemtimes(permute(Y',[3,2,1]),Sc)),[3,2,1])');
            Wc = reshape(Lagrange_dual(Omega,alpha,Pmax),[Nt,Nu]);
            
            Wcres = reshape(Wc,[Nt,1,Nu]); 
            vecWc = reshape(pagemtimes(Wcres,pagectranspose(Wcres)),[Nt^2,Nu]);
            des = real(diag(vecHc*vecWc));
            vecWcsum = vec(Wc*Wc');
            int = real(vecHc*vecWcsum) - des;
            
            gamma = des./(int + sigma2);
            Y = ((int+des+sigma2).^(-1)).'.*reshape(pagemtimes(Sc,Wcres),[Nt,Nu]);
            R = sum(log2(1+gamma));
        end
        W(:,:,c) = Wc;
    end
    % disp(['NCFP_NoSIA: R = ',num2str(R),' bps/Hz']);
end

%% 通过对偶上升法求解功率约束的QCQP-1子问题
function x = Lagrange_dual(A,b,t)
    p = 0;                                          % 设置初始区间的左端点
    q = 20.3;                                       % 设置初始区间的右端点
    c = (p + q)/2;                                  % 拉格朗日乘子，取区间二分点
    interval = q - p;                               % 计算区间大小
    I = sparse(eye(size(A)));                       % 初始化稀疏单位矩阵
    while (interval > 3e-5)                         % 当区间间隔小于阈值，停止迭代
        x = (A + c*I)\b;                            % 计算 x
        if norm(x)^2 > t                
            p = c;                                  % 更新区间左端点
        else                
            q = c;                                  % 更新区间右端点
        end             
        c = (p + q)/2;                              % 更新拉格朗日乘子
        interval = q - p;                           % 计算区间大小
    end
end