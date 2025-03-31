%% PerfectChannelEstimate.m
% 用途：将滤波器形式的信道增益系数变成CSI形式，便于进行MIMO预编码处理

% 输入：prm —— 系统参数及卫星参数，形式为结构体
%      link —— 链路集合，形式为结构体

% 输出：chanMatrix —— 信道矩阵，维度为[天线数×用户数×卫星数]

% 执行示例：
% chanMatrix = PerfectChannelEstimate(prm,link);  

% 最后修改日期：2024年3月3日
% =========================================================================
function chanMatrix = perfectChannelEstimate(prm,link)
    % 内存预分配，三个维度分别对应发射天线，用户数，卫星数
    chanMatrix = zeros(prm.nTxAntennas,prm.nUser,prm.nSatellites);
    for c = 1:prm.nSatellites
        for k = 1:prm.nUser
            % 将chanResponse的数据转换为信道矩阵的形式
            chanMatrix(:,k,c) = reshape(link{k,c}.chanResponse(1,1,:), ...
                prm.nTxAntennas,prm.nRxAntennas).';
        end
    end
end