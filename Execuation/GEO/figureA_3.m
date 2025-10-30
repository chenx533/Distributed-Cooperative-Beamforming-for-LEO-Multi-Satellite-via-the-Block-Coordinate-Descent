clear all;

Monte = 20;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%初始化参数%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
prm.lightSpeed = physconst('LightSpeed');             % 光速
prm.satHeight = 3.5768e7;                             % 卫星轨道高度（km）
prm.nGroup = 7;                                       % 多播组数量
prm.nUser = 3;                                        % 每组用户数量
prm.groupAngle = [90 88.23 88.23 88.23 88.23 88.23 88.23;0 0 60 120 180 240 300]; % 波束离轴角按卫星小区形状排布，见programming idea
% 星地信道参数
prm.bandWidth = 20e6;                                 % 设置带宽，默认为50MHz
prm.carrierFrequency = 2e9;                           % 载波频率为2GHz，S波段
prm.lambda = prm.lightSpeed/prm.carrierFrequency;     % 计算波长
prm.phaseNoiseVar = 10*pi/180;                        % 信道相位噪声偏差为10°
prm.rainFadingMean = -2.6;                            % 雨衰服从对数分布，均值为-2.6dB
prm.rainFadingVar = 1.63;                             % 雨衰服对数分布方差为1.63dB
prm.boltzmann = physconst("Boltzmann");               % 玻尔兹曼常数为1.38×10^-23 J/K

% 用户端接收机参数
prm.noise = 1;                                        % 接收机归一化噪声系数
prm.rxGT = 19;                                        % 接收机的G/T值（dB/K）

% 卫星发射机参数
prm.nTxAntennas = prm.nGroup;                         % 设置卫星发射天线数与波束数相同
prm.txGain = 54;                                      % 发射天线增益（dBi）
prm.angle3db = 0.4011;                                % 卫星发射天线的3dB波束角
prm.snr = 10;                                         % 信噪比
prm.xifit = 1.473;                                    % DVB-S2X拟合系数
prm.iternum = 15;

SNRdB = 0:2:20;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%============================初始化记录变量=================================
Times = zeros(5,Monte);
%==========================================================================

prm = repmat(prm,Monte,1);

for t=1:Monte
    disp(t);
    % seed = randi(500);  
    % disp(seed);
    % rng(t);    %seed=295复现论文中的最小SE柱状图225
    %rng(398);%486 49 353
    
    user = cell(prm(t).nGroup,prm(t).nUser);                    % 用于存放用户参数的结构体数组
    for i = 1:prm(t).nGroup                                  % 生成场景布局
        for n = 1:prm(t).nUser
            user{i,n}.elevationAngle = prm(t).groupAngle(1,i) + 0.05*rand; % 设置用户俯仰角
            user{i,n}.azimuthAngle = prm(t).groupAngle(2,i) + 0.05*rand;   % 设置用户方位角
        end
    end

    %------------------------------卫星多波束信道---------------------------------
    H = generateMultiBeamChannel(prm(t),user);
    
    %-------------------------------波束成形算法----------------------------------
    time = zeros(5,1);
    try
        tic; W1 = NEPvLSE(prm(t),H,'LDD'); time(1) = toc;
        tic; W2 = NEPvLSE(prm(t),H,'WF'); time(2) = toc;
        tic; W5 = CCP_ADMM(prm(t),H); time(5) = toc;
        tic; W3 = MGMBF(prm(t),H); time(3) = toc;
        tic; W4 = SDRHeuristic(prm(t),H); time(4) = toc;
        Times(:,t) = time;
        % --------------------------------性能评估------------------------------------
        % [minSE1(:,t),Rate1(:,:,t),SE1(:,t)] = getSumRate(prm(t),H,W1,SNRdB);
        % [minSE2(:,t),Rate2(:,:,t),SE2(:,t)] = getSumRate(prm(t),H,W2,SNRdB);
        % [minSE3(:,t),Rate3(:,:,t),SE3(:,t)] = getSumRate(prm(t),H,W3,SNRdB);
        % [minSE4(:,t),Rate4(:,:,t),SE4(:,t)] = getSumRate(prm(t),H,W4,SNRdB);
    catch
        disp('原问题不可行或不精确解');
    end
end
