function W = NCFP_ADMM(prm,hl,hg)
    % ========================参数提取和预处理===============================
    Nt = prm.nTxRFchains;                           % 提取天线数
    Nsat = prm.nSatellites;                         % 提取卫星数
    Nlu = prm.nLEOUser;                             % 提取LEO用户数
    Ngu = prm.nGEOUser;                             % 提取GEO用户数
    sigma2 = (db2pow(prm.snr))^(-1);                % 提取噪声并转为线性记法
    th = [(prm.siath/Nsat)*ones(Ngu,1);Nlu];                    % LEO对GEO干扰阈值上限为0.01，功率上限Pmax=Nlu
    tau = prm.sigmaPhaseNoise2;                     % 提取相位噪声

    % LEO-LEO信道预处理
    hres = reshape(hl,[Nt,1,Nlu,Nsat]);               % 重排LEO信道
    A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);    % 计算相位噪声二阶矩阵
    Hl = pagemtimes(hres,pagectranspose(hres)).*repmat(A,[1,1,Nlu,Nsat]);        % 计算LEO信道的二阶统计信息
    S = zeros(size(Hl));
    for i = 1:Nlu
        for j = 1:Nsat
            S(:,:,i,j) = chol(real(Hl(:,:,i,j)+eps*eye(Nt)));
        end
    end
    I = sparse(eye(Nlu));                            % 初始化稀疏单位矩阵

    % ===================初始化变量W0和全局变量gamma, Y======================
    W = rand(Nt,Nlu)+1i*rand(Nt,Nlu);                 % 初始化预编码矩阵W
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);                       % 对初始W进行功率缩放

    for c = 1:Nsat
        Wc = W(:,:,c);
        Hc = Hl(:,:,:,c);
        Sc = S(:,:,:,c);
        vecHc = reshape(pagetranspose(Hc),[Nt^2,Nlu]).';

        Wcres = reshape(Wc,[Nt,1,Nlu]); 
        vecWc = reshape(pagemtimes(Wcres,pagectranspose(Wcres)),[Nt^2,Nlu]);
        des = real(diag(vecHc*vecWc));
        vecWcsum = vec(Wc*Wc');
        int = real(vecHc*vecWcsum) - des;
        
        gamma = des./(int + sigma2);
        Y = ((int+des+sigma2).^(-1)).'.*reshape(pagemtimes(Sc,Wcres),[Nt,Nlu]);
        R = sum(log2(1+gamma));
        R0 = -0.5;
        while (R-R0) > 0.01
            R0 = R;
            Omega = kron(I,sum(reshape(vecnorm(Y).^2,[1,1,Nlu]).*Hc,3));
            alpha = vec(permute(reshape(gamma,[1,1,Nlu]).*(pagemtimes(permute(Y',[3,2,1]),Sc)),[3,2,1])');
            wc = ADMM(Omega,alpha,hg(:,:,c),th);
            Wc = reshape(wc,[Nt,Nlu]);
            
            Wcres = reshape(Wc,[Nt,1,Nlu]); 
            vecWc = reshape(pagemtimes(Wcres,pagectranspose(Wcres)),[Nt^2,Nlu]);
            des = real(diag(vecHc*vecWc));
            vecWcsum = vec(Wc*Wc');
            int = real(vecHc*vecWcsum) - des;
            
            gamma = des./(int + sigma2);
            Y = ((int+des+sigma2).^(-1)).'.*reshape(pagemtimes(Sc,Wcres),[Nt,Nlu]);
            R = sum(log2(1+gamma));
        end
        W(:,:,c) = Wc;
    end
    % disp(['NCFP_ADMM: R = ',num2str(R),' bps/Hz']);
end

%% 通过ADMM方法求解多约束凸QCQP问题
function x = ADMM(A0,b0,h,t)
    rho = 0.2;                      % 惩罚因子，ρ越小越趋于目标的最小化；ρ越大越趋于共识变量一致性的满足
    N = length(b0);                 % 提取优化变量x的维度
    [~,m] = size(h);                % 提取干扰规避约束数量
    M = m + 1;                      % 总的约束数量需增加1（功率约束）
    I = speye(N);                   % 创建与A0维度相同的单位稀疏矩阵

    % 初始化z和u
    z = zeros(N,1,M);               % 初始化z为全零
    u = zeros(N,1,M);               % 初始化u为全零
    iter = 0;                       % 初始迭代下标为0
    while (1)
        %------------------变量更新------------------
        % 更新 x
        x = (A0 + M*rho*I)\(b0 + rho*sum(z+u,3));
        % 更新 z
        for i = 1:m
            zeta = x - u(:,:,i);                    % 计算ζ
            z(:,:,i) = QCQP_1(zeta,h(:,i),t(i));    % 根据QCQP-1程序计算z
        end
        zeta = x - u(:,:,M);                        % 计算ζ
        z(:,:,M) = sqrt(t(end))*zeta/norm(zeta);    % 功率约束的z单独处理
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
function z = QCQP_1(zeta,h,c)
    n = length(h);                  % 提取h的维度，对应每个分块子阵的维度
    lambda = norm(h)^2;             % 计算hh'的最大特征值λ
    ZETA = reshape(zeta,n,[]);      
    chi = h'*ZETA;                  % 计算χ
    chi_norm = norm(chi)^2;         % 计算χ的范数
    if (chi_norm) <= c              % 检查zeta是否能满足干扰阈值约束
        z = zeta;                   % 若是，则以zeta为解
    else
        mu = (sqrt(chi_norm/c)-1)/lambda;    % 计算拉格朗日乘子μ
        z = vec(ZETA-mu/(1+mu*lambda)*h*chi);              % 否则计算满足干扰阈值约束的最优解
    end
end