function [W,obj] = NEPvLSE(prm,H)
%NEPVLSE - 采用 NEPv 非线性特征分解算法和LDD功率分配算法计算波束成形权值
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束和功率约束的频谱效率最大化问题
%   
%   语法
%     W = NEPVLSE(prm,H)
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
%   See also MGMBF, SDRHEURISTIC, CCP_ADMM

    % ----------------------------参数提取----------------------------------
    iter = prm.iterNumNEPv;                       % 提取迭代次数
    Pt = prm.geoPt;                               % 提取功率上限值
    PnVar = prm.geoPnVar;                         % 提取相噪方差
    xifit = prm.xifit;                            % 提取DVB-S2X系数
    snr = prm.geosnr;                             % 提取SNR(dB记法)

    [Nt,K,M] = size(H);                           % 提取天线数/用户数/波束数

    % -----------------------初始化&预计算所需变量----------------------------
    tau = 100;                                    % 设置lSE拟合参数
    X = exp(-PnVar)*(ones(Nt)-eye(Nt))+eye(Nt);   % 计算相位噪声二阶矩阵
    IB = eye(M);                                  % 维度为B的单位阵
    Gmin = zeros(Nt,M);                           % 初始化等效信道Gmin矩阵
    A = zeros(Nt*M,Nt*M,K,M);                     % 初始化A矩阵
    C = zeros(Nt*M,Nt*M,K,M);                     % 初始化C矩阵
    for m = 1:M
        for k = 1:K
            h = H(:,k,m);
            G = (h*h').*X;
            A(:,:,k,m) = kron(IB,G) - (xifit-1)*kron(diag(IB(:,m)),G)/xifit + db2pow(snr)^(-1)*eye(M*Nt);
            C(:,:,k,m) = kron(IB,G) - kron(diag(IB(:,m)),G) + db2pow(snr)^(-1)*eye(M*Nt);
        end
    end

    % 创建非线性函数的句柄
    R = @(w) log2(pagemtimes(pagemtimes(w',A),w)./pagemtimes(pagemtimes(w',C),w));
    coff = @(w) exp(-tau*R(w))./repmat(sum(exp(-tau*R(w)),3),[1,1,K,1]);
    Mfunc = @(w) inv(sum(coff(w).*(C./pagemtimes(pagemtimes(w',C),w)),[3,4])) * sum(coff(w).*(A./pagemtimes(pagemtimes(w',A),w)),[3,4]); % 不动点迭代法
    
    % --------------------------NEPv迭代求解--------------------------------
    w = randn(Nt*M,1,"like",1i);                      % 单位阵初始化，也可采用随机初始化

    obj = zeros(iter,1);
    for t = 1:iter
        w_1 = w;
        w = Mfunc(w)*w;
        % if norm(w-w_1)<0.1 break; end           % 若要加快迭代，可通过w的变化确定是否停止，注意for之后加上w_1=w;
        obj(t) = norm(w-w_1);
    end
    W = reshape(sqrt(Pt)*w/norm(w),[Nt,M]);


    % ---------------------------LDD功率分配--------------------------------
    % 确定每组最差用户下标
    SE = reshape(R(w),[K,M]);
    [~,ind]=min(SE);
    % 获取等效信道二阶信息
    for i = 1:M
        Gmin(:,i) = H(:,ind(i),i);
    end
    EGG = khatrirao(conj(Gmin),Gmin).*vec(X);
    WW = khatrirao(conj(W),W);
    G = real(EGG'*WW);                      
    % 功率分配
    p = powerAllocate_Lagrange(prm,G);
    % ---------------------------------------------------------------------

    % 计算总的波束成形矩阵
    W = W.*sqrt(p).';
end

function p = powerAllocate_Lagrange(prm,H)
    % 参数提取
    M = prm.nGroup;                                                     % 波束数量
    xifit = prm.xifit;                                                  % 提取DVB-S2X系数
    snr = prm.geosnr;                                                   % 提取SNR
    th = prm.qosth;                                                     % SINR阈值
                            
    % 初始化&预计算所需变量               
    p = ones(M,1);                                                      % 初始化功率分配系数
    Pt = sum(p);                                                        % 功率上限
    lambda = ones(M,1);                                                 % 初始拉格朗日乘子
    hbb = diag(H);                                                      % 期望用户的信道
    sigma2 = (db2pow(snr))^(-1);                                        % 噪声
    options = optimset('FunValCheck','on','Display','off');             % fzero函数配置
    t = 0;                                                              % 迭代次数下标
    
    % LDD功率分配
    gamma = (p.*hbb)./(xifit*(H*p-p.*hbb+sigma2));                      % 初始值gamma_0
    y = sqrt((gamma+1).*hbb.*p)./(hbb.*p+xifit*(H*p-p.*hbb+sigma2));    % y的初始值
    while (1)
        ypow = y.^2;                                                    % 记录y平方的临时变量
        for i = 1:M
            if hbb(i)*p(i)-th*xifit*(H(i,:)*p - hbb(i)*p(i) + sigma2) > 0.01    % 验证条件并划分子集
                lambda(i) = 0;                                          % 子集Qbar
            else
                hjm = H(:,i);                                           % 子集Q
                hjm(i) = 0;
                % 开方操作解lambda
                lambda(i) = ypow(i)-(-sqrt((hbb(i)^2)*ypow(i)*(1+gamma(i))./ ...
                    (th*xifit*(H(i,:)*p - hbb(i)*p(i) + sigma2)))-xifit*(ypow + th*lambda).'*hjm)/hbb(i);
            end
        end

        Hjm = H-diag(diag(H));
        p = (ypow.*(1+gamma).*hbb)./((ypow-lambda).*hbb+xifit*((ypow + th*lambda).'*Hjm).').^2; % 更新功率系数p
        
        if (sum(p)>Pt)

            weight = (lambda~=0);
            Pmax = Pt-weight.'*p;
            v = 0;                                                      % 若分配的p不超过总功率，乘子v设置为0
            if sum(~weight)~=0
                findv = @(v) (~weight.')*((ypow.*(1+gamma).*hbb)./((ypow-lambda).*hbb+xifit*((ypow + th*lambda).'*Hjm).'+v).^2)-Pmax;
                [v,~,exitflag] = fzero(findv,0,options);                % 若分配的p超过了总功率，通过数值方法求零点以更新乘子v
                if exitflag < 0
                    p = ones(M,1);
                    disp('部分QoS约束可能无法满足');                       % 若零点求解失败，说明原问题可能没有严格的可行解，直接返回NEPv的优化结果
                    return
                end
            end
            temp = (ypow.*(1+gamma).*hbb)./((ypow-lambda).*hbb+xifit*((ypow + th*lambda).'*Hjm).'+v).^2;
            p(lambda==0)=temp(lambda==0);

        end

        % 更新变量gamma和y
        gamma1 = (p.*hbb)./(xifit*(H*p-p.*hbb+sigma2));
        y1 = sqrt((gamma+1).*hbb.*p)./(hbb.*p+xifit*(H*p-p.*hbb+sigma2));
        % 判断是否达到收敛
        if (norm(y1-y) < 0.001 || t>100)
            break;
        else
            y = y1;
            gamma = gamma1;
        end
        t = t + 1;
    end
end