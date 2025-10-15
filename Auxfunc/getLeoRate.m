function [Rate,SE] = getLeoRate(prm,h,W,int,SNRdB)
% 该函数用于计算低轨卫星系统在协作非相干传输下的频谱效率性能
% 输入：prm —— 系统参数
%       H —— LEO用户信道状态信息
%       W —— LEO卫星预编码矩阵
%       SNRdB —— 信噪比
% 输出：Rate —— 每个用户的频谱效率
%       SE —— LEO系统总频谱效率
    
    Nt = prm.nTxRFchains;                           % 提取天线数
    Nsat = prm.nSatellites;                         % 提取卫星数
    Nu = prm.nLEOUser;                              % 提取LEO用户数
    sigma2 = (db2pow(SNRdB)).^(-1);                 % 提取噪声并转为线性记法
    %tau = prm.sigmaPhaseNoise2;                     % 提取相位噪声
    %omega = exp(-prm.sigmaPhaseNoise2/2);
    h = h.*exp(1i*rand([Nt,Nu,Nsat]));

    hres = reshape(h,[Nt,1,Nu,Nsat]);               % 重排LEO信道
    %A = exp(-tau)*(ones(Nt,Nt)-eye(Nt))+eye(Nt);    % 计算相位噪声二阶矩阵
    H = pagemtimes(hres,pagectranspose(hres));%.*repmat(A,[1,1,Nu,Nsat]);        % 计算LEO信道的二阶统计信息

    HW = pagemtimes(pagectranspose(h),W);
    varphi = zeros(Nsat,Nu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));              % 计算中间变量φ
    end
    % 计算中间变量ψ
    vecW = reshape(pagemtimes(W,pagectranspose(W)),[Nt^2,1,Nsat]);
    vecHl = pagetranspose(reshape(pagetranspose(H),[Nt^2,Nu,Nsat]));
    psi = reshape(real(pagemtimes(vecHl,vecW)),[Nu,Nsat]).';
    
    L = length(SNRdB);
    gamma = zeros(Nu,L);
    Rate = zeros(Nu,L);
    % 计算信干噪比和谱效
    for i=1:L
        gamma(:,i) = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + int.' + sigma2(i));    % 根据中间变量计算每用户信干噪比
        Rate(:,i) = log2(1+gamma(:,i));                                                     % 根据中间变量计算每用户频谱效率
    end
    SE = sum(Rate);
end