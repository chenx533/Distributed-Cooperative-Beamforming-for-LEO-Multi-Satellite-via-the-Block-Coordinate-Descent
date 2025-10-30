clear all;
clc;

Monte = 100;
prm.nGroup = 7;                                       % 多播组数量
prm.nReflector = prm.nGroup;                          % 设置卫星发射天线数与波束数相同
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.xifit = 1.473;                                    % DVB-S2X拟合系数
prm.snr = 10;                                         % 信噪比

SNRdB = 0:2:20;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%============================初始化记录变量=================================
minSE1 = zeros(prm.nGroup,Monte);
minSE2 = zeros(prm.nGroup,Monte);
minSE3 = zeros(prm.nGroup,Monte);
minSE4 = zeros(prm.nGroup,Monte);
SE1 = zeros(length(SNRdB),Monte);
SE2 = zeros(length(SNRdB),Monte);
SE3 = zeros(length(SNRdB),Monte);
SE4 = zeros(length(SNRdB),Monte);
Rate1 = zeros(prm.nUserPerGroup,prm.nGroup,Monte);
Rate2 = zeros(prm.nUserPerGroup,prm.nGroup,Monte);
Rate3 = zeros(prm.nUserPerGroup,prm.nGroup,Monte);
Rate4 = zeros(prm.nUserPerGroup,prm.nGroup,Monte);
%==========================================================================

prm = repmat(prm,Monte,1);

parfor t=1:Monte
    disp(t);
    % seed = randi(500);  
    % disp(seed);
    % rng(t);    %seed=295复现论文中的最小SE柱状图225
    % rng(398);%486 49 353


    %------------------------------卫星多波束信道---------------------------------
    %chann = load("20LEO_36LU_35GU_7_5/channMatrix_Monte_"+num2str(t)+".mat");
    chann = load("Channel_Data/20LEO_36LU_35GU_7_5/channMatrix_Monte_"+num2str(t)+".mat");
    Hg = chann.Hgg;
    
    %-------------------------------波束成形算法----------------------------------

    W1 = NEPvLSE(prm(t),Hg,'LDD');
    W2 = MGMBF(prm(t),Hg);
    W3 = SDRHeuristic(prm(t),Hg);
    W4 = CCP_ADMM(prm(t),Hg);
    % --------------------------------性能评估------------------------------------
    [minSE1(:,t),Rate1(:,:,t),SE1(:,t)] = getSumRate(prm(t),Hg,W1,SNRdB);
    [minSE2(:,t),Rate2(:,:,t),SE2(:,t)] = getSumRate(prm(t),Hg,W2,SNRdB);
    [minSE3(:,t),Rate3(:,:,t),SE3(:,t)] = getSumRate(prm(t),Hg,W3,SNRdB);
    [minSE4(:,t),Rate4(:,:,t),SE4(:,t)] = getSumRate(prm(t),Hg,W4,SNRdB);

end