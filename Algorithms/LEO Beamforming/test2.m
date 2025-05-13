function W = PBCD_ext(prm,hl,hg)
    % -----------------------参数提取和预处理--------------------------------
    Nt = prm.nTxRFchains;
    Nsat = prm.nSatellites;
    Nlu = prm.nLEOUser;
    Ngu = prm.nGEOUser;
    snrdb = prm.snr;

    % 噪声、干扰阈值和功率上限
    sigma2 = (db2pow(snrdb))^(-1);                  % 提取噪声并转为线性记法
    th = [0.01*ones(Ngu,1);Nlu];                   % LEO对GEO干扰阈值上限为0.025，功率上限Pmax=Nlu
        
    % LEO-LEO信道预处理  
    hres = reshape(hl,[Nt,1,Nlu,Nsat]);             % 重排LEO信道
    Hl = pagemtimes(hres,pagectranspose(hres));     % 计算每个LEO信道向量的协方差

    % LEO-GEO信道预处理
    lgCSI = cell(Ngu,Nsat);
    for i = 1:Ngu
        for j = 1:Nsat
            lgCSI{i,j}.h = hg(:,i,j);
            % [Q,D] = eig(hg(:,i,j)*hg(:,i,j)');
            % lgCSI{i,j}.Q = Q;
            % lgCSI{i,j}.d = diag(D);
            % [lgCSI{i,j}.lambda,ind] = max(lgCSI{i,j}.d);
            lgCSI{i,j}.lambda = 1;
            % lgCSI{i,j}.q = Q(:,ind);
        end
    end

    % -------------------初始化变量W0和全局变量gamma, Y----------------------
    W = rand(Nt,Nlu)+1i*rand(Nt,Nlu);
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);
    
    % 局部节点上传压缩信息
    HW = pagemtimes(pagectranspose(hl),W);
    varphi = zeros(Nsat,Nlu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));
    end
    psi = reshape(sum(abs(HW).^2,2),[Nlu,Nsat]).';
    
    % 全局变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
    R = sum(log2(1+gamma));
    
    %----------------------------FP迭代更新--------------------------------
    R0 = -0.1;
    while (R-R0) > 0.5
        R0 = R 
        % disp(["R0 = ",num2str(R0)]);
        % 分布式更新局部变量
        parfor c = 1:Nsat
            hc = hl(:,:,c);
            Hc = Hl(:,:,:,c);
            yc = Y(c,:).';
            alpha = vec(sqrt(1+gamma).*yc'.*hc);
            Omega = kron(sparse(eye(Nlu)),real(sum(reshape(vecnorm(Y).^2,[1,1,Nlu]).*Hc,3)));

            % 通过ADMM方法求解多约束凸QCQP问题
            wc = ADMM(Omega,alpha,lgCSI(:,c),th);
            W(:,:,c) = reshape(wc,[Nt,Nlu]);

            % 局部节点上传压缩信息varphi
            HW(:,:,c) = hl(:,:,c)'*W(:,:,c);
            varphi(c,:) = diag(HW(:,:,c));
        end

        % 局部节点上传压缩信息psi
        psi = reshape(sum(abs(HW).^2,2),[Nlu,Nsat]).';
        
        % 更新全局变量
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
        R = sum(log2(1+gamma));
    end
    disp(['R = ',num2str(R)]);
    %----------------------------------------------------------------------
end

%% 通过ADMM方法求解多约束凸QCQP问题
function x = ADMM(A0,b0,h,t)
%----------------------说明---------------------------
% 该函数求解如下的凸QCQP问题：
%  min   x'*A0*x - 2*real(b0'*x)
%  s.t.  x'*A{i}*x <= t(i), i = 1,...,K+1
% 其中A{i}通过输入参数h运算得来。为了减少参数传递的数据量，
% 直接采用原始变量h进行传参
%-----------------------------------------------------
    rho = 0.1;          % 惩罚因子，ρ越小越趋于目标的最小化；ρ越大越趋于共识变量一致性的满足
    N = length(b0);     % 提取优化变量x的维度
    m = length(h);      % 提取分段变量长度和干扰规避约束数量
    M = m + 1;          % 总的约束数量需增加1（功率约束）
    I = speye(N);       % 创建与A0维度相同的单位稀疏矩阵

    % 初始化z和u
    z = zeros(N,1,M);
    u = zeros(N,1,M);
    iter = 0;
    while (1)
        %------------------变量更新------------------
        % 更新 x
        x = (A0 + M*rho*I)\(b0 + rho*sum(z+u,3));
        % 更新 z
        for i = 1:m
            zeta = x - u(:,:,i);
            z(:,:,i) = QCQP_1(zeta,h{i},t(i));
        end
        zeta = x - u(:,:,M);
        z(:,:,M) = sqrt(t(end))*zeta/norm(zeta);    %z(:,:,M) = PowerScale(zeta,t(M));
        % 更新 u
        u = u + z - x;
        %-----------------迭代停止条件----------------
        if (norm(sum(z-x,3)) < 1e-2) || (iter > 600)
            break;
        end
        iter = iter + 1;
    end
end

%% 通过KKT条件求解干扰规避的QCQP-1子问题
function z = QCQP_1(zeta,A,c)
    [n,~] = size(A.h);            % 提取h的维度，对应每个分块子阵的维度
    ZETA = reshape(zeta,n,[]);
    qzeta_norm = norm(A.h'*ZETA)^2;
    if (qzeta_norm) <= c
        z = zeta;
    else
        % H = h*h';
        % [Q,D] = eig(H);                                     % 对信道的协方差矩阵进行特征值分解
        % [lambda,ind] = max(diag(D));                        % 取出最大特征值对应的下标
        % q = Q(:,ind);                                       % 取出最大特征值对应的特征向量，max(diag(D))*q*q' == H
        mu = (sqrt(A.lambda*qzeta_norm/c)-1)/A.lambda;        % 计算拉格朗日乘子μ
        % s = (ones(n,1) + mu*A.d).^(-1);                     % 计算对角线元素
        % z = vec(A.Q*diag(s)*A.Q'*ZETA);                     % 计算z
        % z = vec((eye(n)-mu/(1+mu)*(A.q*A.q'))*ZETA);
        z = vec(ZETA-mu/(1+mu)*A.h*(A.h'*ZETA));%z = vec(ZETA-mu/(1+mu)*A.q*(A.q'*ZETA));
    end
end

%% 根据KKT条件的原理求解不等式功率约束的QCQP-1问题
% 该函数对应ADMM中的z(:,:,M) = PowerScale(zeta,t(M));
% 若为等式功率约束，则无需使用该函数，直接在ADMM中做功率归一化
% function z = PowerScale(zeta,c)
%     if (zeta'*zeta) <= c
%         z = zeta;
%     else
%         z = sqrt(c)*zeta/norm(zeta);
%     end
% end