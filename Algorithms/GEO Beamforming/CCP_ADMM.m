function [W,obj] = CCP_ADMM(prm,H)
%CCP_ADMM - 采用 CCP 凹凸算法和ADMM算法计算波束成形权值
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束的最小化发射功率问题
%   
%   语法
%     W = CCP_ADMM(prm,H)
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
%   See also NEPVLSE, MGMBF, SDRHEURISTIC, CCP_ADMM
    
    % ----------------------------参数提取----------------------------------
    [Nt,Nu,B] = size(H);                    % 提取天线数/用户数/波束数
    sigma2 = (db2pow(prm.geosnr))^(-1);     % 噪声
    Pt = prm.geoPt;                         % 提取功率上限值
    maxIter = prm.iterNumNEPv;              % 提取最大迭代次数
    th = prm.qosth*prm.xifit;               % SINR阈值（QoS约束）
    
    % -----------------------初始化&预计算所需变量----------------------------
    rho = 0.1;                              % ADMM惩罚因子
    Hres = reshape(H,[Nt,Nu*B]);            % 重新整合维度
    A = inv((2 + rho)*eye(Nt) + rho*(Hres*Hres'));
    Wt = (1+1i)*eye(Nt,B)/sqrt(B);          % 初始化Wt
    W = zeros(Nt,B);
    obj = zeros(maxIter,1);
    
    % -----------------------CCP-ADMM波束成形算法----------------------------
    tsca = 0;
    for t = 1:maxIter 
        tsca = tsca + 1;
        %................ 求解子问题Q(t) ..................
        W0 = Wt;                            % 在子问题中初始化W
        Z = zeros(Nt,B);                    % 初始化z
        lambda = zeros(Nu*B,B);             % 初始化λ
        Gamma = zeros(Nu*B,B);
    
        % 更新Gamma，按用户k子问题依次更新
        tadmm = 0;
        while (1)
            tadmm = tadmm + 1;
            for i = 1:Nu*B
                mk = ceil(i/Nu);
                hk = Hres(:,i);
                a = th*(sum(norm(hk'*W0-lambda(i,:))^2)-abs(hk'*W0(:,mk)-lambda(i,mk))^2);
                b = -2*abs(hk'*Wt(:,mk))^2;
                c = th*sigma2 - 2*real(Wt(:,mk)'*hk*(hk'*W0(:,mk)-lambda(i,mk))) + abs(hk'*Wt(:,mk))^2;
                if (a+c) < 0
                    pi = 0;
                else
                    p1 = b*th^2;
                    p2 = 2*b*th + c*th^2;
                    p3 = b + 2*c*th;
                    p4 = c + a;
                    rt = roots([p1 p2 p3 p4]);
                    id = ~imag(rt);
                    sre = rt(id);
                    pi = sre(sre>0);
                end
                Gamma(i,:) = (hk'*W0 - lambda(i,:))./(pi*th + 1);
                Gamma(i,mk) = pi*hk'*Wt(:,mk) + hk'*W0(:,mk) - lambda(i,mk);
            end
        
            % 更新v，按天线n子问题依次更新
            U = W0 - Z;
            for i = 1:Nt
                V(i,:) = min(sqrt(Pt)/norm(U(i,:)),1)*U(i,:);
            end
    
            % 更新w，直接用全局信息更新
            for i = 1:B
                W(:,i) = A*(rho*(V(:,i)+Z(:,i)) + rho*sum(Hres.*(Gamma(:,i).'+lambda(:,i).'),2));
            end
    
            % 更新对偶变量λ和z
            lambda = lambda + (Gamma-Hres'*W);
            Z = Z + (V-W);

            if (norm(W-W0)<0.001)||(tadmm>400)  % ADMM迭代停止条件
                break
            else
                W0 = W;
            end
        end
        obj(t) = norm(W-Wt);
        %................................................
        if (norm(W-Wt)<1e-12)   % CCP迭代停止条件
            break;
        else
            Wt = W;
        end
    end
end
