%% figureA_2.m 评估GEO算法收敛性能vs迭代次数
% 点击运行，等待出图即可
%
% tip：这个脚本运行速度比figureA_1.m稍慢一点，但同样很快，稍等片刻即可完成

clear all;
clc;

Monte = 100;

prm.nReflector = 7;                                   % 设置卫星发射天线数
prm.nGroup = prm.nReflector;                          % 多播组数量，与天线（波束）数相同
prm.nUserPerGroup = 10;                               % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % 总GEO用户数量

prm.xifit = 1;                                    % DVB-S2X拟合系数
prm.qosth = 4;                                        % QoS速率阈值
prm.geoPt = 2;                                        % 功率上限
prm.geosnr = 10;                                      % GEO系统信噪比
prm.geoPnVar = (10*pi/180)^2;                         % GEO波束成形算法设定相位噪声为 15°
prm.geoPN = 10*pi/180;                                % Hgg信道相位噪声为 15°
prm.iterNumNEPv = 25;                                 % 算法外层迭代次数

Iteration = 1:1:prm.iterNumNEPv;
L = length(Iteration);

%============================初始化记录变量=================================
RD1 = zeros(L,Monte);
RD2 = zeros(L,Monte);
RD3 = zeros(L,Monte);
RD4 = zeros(L,Monte);
%==========================================================================

prm = repmat(prm,Monte,1);

parfor t = 1:Monte
    disp(t);

    %-----------------------------加载卫星多波束信道-------------------------------
    chann = load("20LEO_36LU_GU_7_"+num2str(prm(t).nUserPerGroup)+"_54dBi/channMatrix_Monte_"+num2str(t)+".mat");
    Hg = chann.Hgg;

    %-------------------------------波束成形算法----------------------------------
    [W1,obj1] = NEPvLSE(prm(t),Hg);
    [W2,obj2] = MGMBF(prm(t),Hg);
    [W3,obj3] = SDRHeuristic(prm(t),Hg);
    [W4,obj4] = CCP_ADMM(prm(t),Hg);
    %--------------------------------性能评估------------------------------------
    RD1(:,t) = obj1;
    RD2(:,t) = obj2;
    RD3(:,t) = obj3;
    RD4(:,t) = obj4;

end

RD1 = sum(log(RD1),2)/Monte;
RD2 = sum(log(RD2),2)/Monte;
RD3 = sum(log(RD3),2)/Monte;
RD4 = sum(log(RD4),2)/Monte;

figure;semilogy(exp([RD1 RD2 RD3 RD4]));   % 指数后再取对数是为了让图呈现对数刻度