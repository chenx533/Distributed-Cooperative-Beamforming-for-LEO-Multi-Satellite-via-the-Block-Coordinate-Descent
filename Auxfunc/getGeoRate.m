function [minSE,Rate,SE] = getGeoRate(prm,H,W,SNRdB,NameValue)
%GETGEORATE - 计算GEO多播系统的频谱效率
%   此 MATLAB 函数在给定的 prm 系统参数配置下，针对GEO-GU信道矩阵 H 和数字预编码权值 W，计算
%   不同SNR对应的频谱效率
%   
%   语法
%     minSE = GETGEORATE(prm,H,W)
%     [minSE,Rate] = GETGEORATE(prm,H,W)
%     [minSE,Rate,SE] = GETGEORATE(prm,H,W)
%
%     minSE = GETGEORATE(prm,H,W,SNRdB)
%     [minSE,Rate] = GETGEORATE(prm,H,W,SNRdB)
%     [minSE,Rate,SE] = GETGEORATE(prm,H,W,SNRdB)
%
%     [___] = GETGEORATE(___,Name,Value)
%   
%   输入参数
%     prm - 系统参数配置
%       结构体
%     H - 信道矩阵
%       复数 Nt×K×M 矩阵
%     W - 数字预编码权值
%       复数 Nt×M 矩阵
%     SNRdB - 信噪比参数
%       10（默认值）| 标量 | 向量
%
%   名称-值参数
%     int - LEO系统干扰水平
%       全零矩阵（默认值）| K×M 矩阵
%
%   输出参数
%     minSE - 每组的最低速率
%       K×1 向量
%     Rate - 每个用户的速率
%       K×M 矩阵
%     SE - 系统和速率
%       L×1 向量
%
%   See also MGMBF, SDRHEURISTIC, CCP_ADMM

    arguments
        prm
        H
        W 
        SNRdB double = 10
        NameValue.interference double = zeros(size(H,3),size(H,2))
    end
    
    [~,K,B] = size(H);
    Rate = zeros(K,B);
    for i=1:B
        temp = abs(W'*H(:,:,i)).^2;
        desire = temp(i,:);
        interf = sum(temp)-desire;
        Rate(:,i) = log2(1 + desire./(prm.xifit*(interf+NameValue.interference(i,:)+1/prm.geosnr))).';
    end
    minSE = min(Rate);
    %SE = K*sum(minSE);
    
    
    % 不同信干噪比下的总频谱效率
    snr = db2pow(SNRdB);                % 线性记法的信干噪比
    SE = zeros(length(snr),1);
    
    for j = 1:length(snr)
        for i=1:B
            temp = abs(W'*H(:,:,i)).^2;
            desire = temp(i,:);
            interf = sum(temp)-desire;
            SE(j) = SE(j)  + K*min(log2(1 + desire./(prm.xifit*(interf+NameValue.interference(i,:)+1/snr(j)))));
        end
    end

end