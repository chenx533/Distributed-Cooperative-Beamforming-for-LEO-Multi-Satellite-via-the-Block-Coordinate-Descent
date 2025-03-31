%% getDelayCSI.m
% 用途：生成CSI矩阵

% 输入：prm —— 系统参数，采用结构体保存

% 输出：h —— 用户信道，双精度矩阵，维度为[RF链路数×用户数×卫星数]
%      delay —— 链路时延，结构体，维度为[用户数×卫星数]

% 执行示例：
% [h,delay] = getDelayCSI(prm);

% 备注：由于天线阵元维数过高，为了降低运算量，此处的CSI矩阵进行了降维操作。与5G波
% 束管理思想或卫星中的固定波位思想类似，首先基于DFT码本生成特定区域的模拟波束，根
% 据预波束进行CSI探测。因此，CSI维度由"用户数×天线数"降维至"用户数×射频链路数"。
% 相当于通过基带的波束成形算法，将多个用户数据流调制到不同的射频链路进行发射。

% 最后修改日期：xxx
% =========================================================================
function h = getDelayCSI(prm)
    % 随机添加地面用户
    userLocation = [5.5+3*rand(prm.nUser,1),-62+3*rand(prm.nUser,1)];   % 随机生成用户坐标
    rx = groundStation(prm.scenario,userLocation(:,1),userLocation(:,2)); % 添加地面接收机

    % 初始化星地链路对象
    link = cell(prm.nUser,prm.nSatellites);

    % 生成NTN-CDL信道
    for k = 1:prm.nUser

        % 获取用户k观测到各卫星的方位角、俯仰角和距离
        [azimuth,elevation,range] = aer(rx(k),prm.satellite,prm.observeTime);

        for c = 1:prm.nSatellites
            link{k,c}.environment = 'Suburban';     % 设置传播环境
            link{k,c}.propagation = 'LOS';          % 设置传播条件
            link{k,c}.azimuth = azimuth(c);         % 设置方位角
            link{k,c}.elevation = elevation(c);     % 设置俯仰角
            link{k,c}.range = range(c);             % 设置距离

            % 设置多普勒频偏
            dopplerOffset = (prm.satSpeed*prm.carrierFrequency*earthRadius* ...
                cosd(link{k,c}.elevation))/(prm.lightSpeed*(earthRadius+prm.satHeight));
            link{k,c}.dopplerOffset = dopplerOffset;

            % 生成链路信道响应
            [ntnChan,chanResponse,pathGain,sampleTimes] = generateNTNChannel(prm,link{k,c});
            link{k,c}.ntnCDL = ntnChan;
            link{k,c}.pathGain = pathGain;
            link{k,c}.sampleTime = sampleTimes;
            link{k,c}.chanResponse = chanResponse;
        end
    end

    % 根据仿真的NTN CDL信道，获取探测的CSI
    chanMatrix = perfectChannelEstimate(prm,link);
    h = SoundChanStateInfo(prm,link,chanMatrix);
end