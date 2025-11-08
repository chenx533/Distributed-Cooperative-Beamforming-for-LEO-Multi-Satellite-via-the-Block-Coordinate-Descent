function [w,obj] = SDRHeuristic(prm,H)
%SDRHEURISTIC - 采用 SDR 半正定松弛算法和启发式功率分配算法计算波束成形权值
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束和功率约束的频谱效率最大化问题
%   
%   语法
%     W = SDRHEURISTIC(prm,H)
%   
%   输入参数
%     prm - 系统参数配置
%       结构体
%     H - 信道矩阵
%       复数 Nt×K×M 矩阵
%
%   输出参数
%     W - 数字预编码权值
%       复数 Nt×M 矩阵
%
%   See also NEPVLSE, MGMBF, CCP_ADMM

    % ----------------------------参数提取----------------------------------
    [Nt,K,M] = size(H);                           % 提取天线数/用户数/波束数
    Pt = prm.geoPt;                               % 提取功率上限值
    snr = prm.geosnr;                             % 提取SNR(dB记法)
    th = prm.qosth;                               % SINR阈值（QoS约束）
    xifit = prm.xifit;                            % 提取DVB-S2X系数
    maxIter = prm.iterNumNEPv;                    % 提取最大迭代次数

    % -----------------------初始化&预计算所需变量----------------------------
    obj = zeros(maxIter,1);
    delta = 0.1;                                  % 步长
    sigma2 = (db2pow(snr))^(-1);                  % 计算噪声(线性记法)
    X = getChannelCorr(H);                        % 获取二阶信道矩阵，维度为[天线数×天线数×用户数×用户组数]
    [H_qos_des, H_qos_int] = getQoSChannMat(X);   % 生成便于CVX处理的信道矩阵
    w = 1*(1+1i)*eye(Nt,M);

    % ---------------------SDRHeuristic波束成形算法--------------------------
    p0 = zeros(1,M);
    for t = 1:maxIter
        w0 = w;
        %-----------------------------计算γ--------------------------------
        [minSE,Rate,~] = getGeoRate(prm,H,w,snr);
        gamma = repelem(2.^(minSE)-1,K).';
        %-----------------------------求解w--------------------------------
        cvx_clear
        cvx_solver SeDuMi
        cvx_begin sdp quiet
            variable W(Nt,Nt,M) hermitian
            minimize trace(sum(W,3))
            subject to
                real(H_qos_des*vec(W)) - xifit*max(gamma,th).*(real(H_qos_int*vec(W)-H_qos_des*vec(W)) + sigma2) >= zeros(K*M,1);
                W >= 0;
        cvx_end
        w = recover_weight(W);                    % 从半正定矩阵恢复w
        %-----------------------------计算p--------------------------------
        p = vecnorm(w).^2;
        s = log(p);
        v = w./sqrt(p);
        %-----------------------------选择k--------------------------------
        [~,ind] = min(Rate);
        Gmin = zeros(Nt,M);
        for i = 1:M
            Gmin(:,i) = H(:,ind(i),i);
        end
        V = abs(Gmin'*v).^2;
        %-----------------------------计算r--------------------------------
        z = sigma2./diag(V);
        nu = V./diag(V) - eye(M);
        I = sum(p.*nu,2) + z;
        sinr = p.'./I;
        g = -1./(sinr.*I);
        r = p.'.*(g - sum(nu.*sinr.*g,2));
        s = s - (delta*r).';
        p = exp(s);
        p = p/sum(p)*Pt;
        %-----------------------------更新w--------------------------------
        w = sqrt(p).*v;
        obj(t) = norm(w0-w);
        if sum(abs(p-p0))<1e-12
            break
        else
            p0 = p;
        end
    end
end

function X = getChannelCorr(H)
    [Nt,K,M] = size(H);
    X = zeros(Nt,Nt,K,M);
    for i = 1:M
        for u = 1:K
            h = H(:,u,i);
            corr = h*h';
            X(:,:,u,i) = corr;
        end
    end
end

function [H_qos_des, H_qos_int] = getQoSChannMat(X)
    [Nt,~,K,M] = size(X);
    H_qos_des = [];
    H_qos_int = zeros(K*M, Nt*Nt*M);
    for i = 1:M
        temp_des = reshape(X(:,:,:,i), [Nt*Nt,K]).';
        temp_int = repmat(temp_des,[1,M]);
        H_qos_des = blkdiag(H_qos_des,temp_des);
        index = (i-1)*K+1:i*K;
        H_qos_int(index,:) = temp_int;
    end
end

function w = recover_weight(W)
    [Nt,~,M] = size(W);
    w = zeros(Nt,M);
    for i = 1:M
        [V,D] = eig(W(:,:,i));
        [d,ind] = sort(diag(D));
        U = V(:,ind);
        w(:,i) = sqrt(d(end))*U(:,end);
    end
end