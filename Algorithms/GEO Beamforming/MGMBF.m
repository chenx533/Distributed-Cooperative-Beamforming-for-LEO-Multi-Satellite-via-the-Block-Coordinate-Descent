function [W,obj] = MGMBF(prm,H)
%MGMBF - 采用 CCCP 算法计算波束成形权值
%   此 MATLAB 函数针对信道矩阵 H 和给定的系统参数配置 prm，返回数字预编码权值 W，主要
%   解决满足QoS约束和功率约束的频谱效率最大化问题
%   
%   语法
%     W = MGMBF(prm,H)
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
%   See also NEPVLSE, SDRHEURISTIC, CCP_ADMM

    % ----------------------------参数提取----------------------------------
    [Nt,K,M] = size(H);                                       % 提取天线数/用户数/波束数
    sigma2 = (db2pow(prm.geosnr))^(-1);                       % 提取噪声(线性记法)
    th = prm.qosth;                                           % SINR阈值（QoS约束）
    Pt = prm.geoPt;                                           % 提取功率上限值
    xifit = prm.xifit;                                        % 提取DVB-S2X系数
    maxIter = prm.iterNumNEPv;                                % 提取最大迭代次数

    % -----------------------初始化&预计算所需变量----------------------------
    obj = zeros(1,maxIter);
    extract = ones(K*M,M) - kron(eye(M),ones(K,1));           % 辅助矩阵
    W0 = (1+1i)*eye(Nt,M)/sqrt(M);                            % 初始化波束成形矩阵W
    % CVX求解过程用到的变形信道矩阵
    H_2D = reshape(H,[Nt,K*M]);
    H_rsp1 = H_2D';
    H_rsp2 = permute(H_2D,[1,3,2]); 

    % -------------------------CCCP波束成形算法------------------------------
    usrSINR = (sum_square_abs(H_rsp1*W0,2) + sigma2)./( ...
        sum_square_abs((H_rsp1*W0).*extract,2) + sigma2) - 1; % 计算gamma初始值
    sinr0 = min(reshape(usrSINR,[K,M])).';                    % 计算初始SINR
    % 外层SCA迭代
    for t = 1:maxIter    
        H_rsp1W0 = H_rsp1*W0;                                 % 辅助计算的中间变量
        sinr0s = repelem(sinr0,K);                            % 按用户数扩展的gamma

        % 更新展开点的函数值F(t-1)
        F = (sum_square_abs(H_rsp1W0,2) + sigma2)./(1 + sinr0s/xifit);
        
        % 计算nablaF(t-1)
        a = permute(2*H_rsp1W0./(1 + sinr0s/xifit),[3,2,1]);
        nFW = reshape(pagemtimes(H_rsp2,a),[Nt*M,K*M]);       % 计算对W的导数部分
        %................................................
        temp = reshape(-F./(1 + sinr0s/xifit),[K,M]).';       % 计算对gamma的导数部分
        nFgam = [];
        for i = 1:M;  nFgam=blkdiag(nFgam,temp(i,:));  end
        %................................................
        nablaF = [nFW;nFgam];                                 % 更新一阶导数矩阵

        % CVX求解
        cvx_clear;
        cvx_solver SeDuMi;
        cvx_expert true;
        cvx_begin quiet
            variable W(Nt,M) complex
            variable sinr(M,1)
            maximize K*sum_log(1+sinr/xifit)/log(2)
            subject to
                % P4约束C9
                (sum_square_abs((H_rsp1*W).*extract,2) + sigma2) - F - real(nablaF'*[vec(W)-vec(W0);sinr-sinr0]) <= 0;  % F为展开点的函数值，nablaF为F矩阵函数对变量W和y的一阶导
                % P3约束C8
                sinr >= th*xifit;
                % P1约束C5
                sum_square_abs(vec(W)) <= Pt;
        cvx_end

        obj(t) = norm(W-W0);

        % if abs(sum_log(1+sinr/xifit)-sum_log(1+sinr0/xifit))<=1e-12
        %     return
        % else
        W0 = W;                                           % 更新W的展开点
        sinr0 = sinr;                                     % 更新y的展开点
        % end
    end
end