%% figureA_1.m 评估GEO算法性能随SNR的变化
% 首先将参数 “prm.nUserPerGroup = xx” 改为5，点击运行
% 运行完毕后，执行命令“plot([ave_SE1 ave_SE2 ave_SE3 ave_SE4])”
% 接着将参数 “prm.nUserPerGroup = xx” 改为10，点击运行
% 运行完毕后，执行命令“hold on; plot([ave_SE1 ave_SE2 ave_SE3 ave_SE4])"
% 
% tip：这个脚本运行速度很快，稍等片刻即可完成

clear all;
clc;

Monte = 100;

prm.nReflector = 7;                                   % 设置卫星发射天线数
prm.nGroup = prm.nReflector;                          % 多播组数量，与天线（波束）数相同
prm.nUserPerGroup = 10;                               % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % 总GEO用户数量

prm.xifit = 1;                                        % DVB-S2X拟合系数
prm.qosth = 4;                                        % QoS速率阈值
prm.geoPt = 2;                                        % 功率上限
prm.geosnr = 10;                                      % GEO系统信噪比
prm.geoPnVar = (15*pi/180)^2;                         % GEO波束成形算法设定相位噪声为 15°
prm.geoPN = 15*pi/180;                                % Hgg信道相位噪声为 15°
prm.iterNumNEPv = 15;                                 % 算法外层迭代次数

SNRdB = 0:2:20;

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

parfor i=1:Monte
    disp(i);

    %-----------------------------加载卫星多波束信道-------------------------------
    chann = load("20LEO_36LU_GU_7_"+num2str(prm(i).nUserPerGroup)+"_54dBi/channMatrix_Monte_"+num2str(i)+".mat");
    Hg = chann.Hgg;                                     % 实际信道
    csi = Hg.*exp(1i*prm(i).geoPN*randn(size(Hg)));     % 探测到的有误差CSI
    
    %-------------------------------波束成形算法----------------------------------
    W1 = NEPvLSE(prm(i),csi);
    W2 = MGMBF(prm(i),csi);
    W3 = SDRHeuristic(prm(i),csi);
    W4 = CCP_ADMM(prm(i),csi);
    
    % --------------------------------性能评估------------------------------------
    [minSE1(:,i),Rate1(:,:,i),SE1(:,i)] = getGeoRate(prm(i),Hg,W1,SNRdB);
    [minSE2(:,i),Rate2(:,:,i),SE2(:,i)] = getGeoRate(prm(i),Hg,W2,SNRdB);
    [minSE3(:,i),Rate3(:,:,i),SE3(:,i)] = getGeoRate(prm(i),Hg,W3,SNRdB);
    [minSE4(:,i),Rate4(:,:,i),SE4(:,i)] = getGeoRate(prm(i),Hg,W4,SNRdB);

end

ave_SE1 = sum(SE1,2)/Monte;
ave_SE2 = sum(SE2,2)/Monte;
ave_SE3 = sum(SE3,2)/Monte;
ave_SE4 = sum(SE4,2)/Monte;