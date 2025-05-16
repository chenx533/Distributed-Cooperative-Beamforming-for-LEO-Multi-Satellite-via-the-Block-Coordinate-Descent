clear all;
clc;

% prm.earthRadius = physconst('EarthRadius');           % 地球半径
% prm.lightSpeed = physconst('LightSpeed');             % 光速
% prm.startTime = datetime(2023,10,8,12,00,0);          % 起始时间为2023年10月8日12:00:00 UTC
% prm.stopTime = datetime(2023,10,9,13,00,0);           % 结束时间为2023年10月9日13:00:00 UTC
% prm.observeTime = datetime(2023,10,8,14,32,38);       % 观测时间为2023年10月8日14:32:38 UTC
% prm.satSpeed = 7562.2;                                % 卫星运行速度为7562.2m/s
% prm.satHeight = 600000;                               % 卫星轨道高度为600km
prm.nSatellites = 4;                                    % 卫星数量

% 产生多卫星场景
% prm.scenario = satelliteScenario(prm.startTime,prm.stopTime,1); % 场景采样间隔1s
% tleFile = "4LEO_multisatellites.tle";                       
% prm.satellite = satellite(prm.scenario,tleFile);      % 导入TLE文件，可选项： "largeConstellation.tle", "leoSatelliteConstellation.tle"
% [prm.satPosition,~] = states(prm.satellite,prm.observeTime,'CoordinateFrame','geographic');      % 获取卫星坐标，按[纬度，经度，高程]

% LEO星地信道参数
% prm.chanType = 'Narrowband';                          % 信道类型为窄带
% prm.sampleRate = 2880e3;                              % 设置带宽，默认为2880kHz
% prm.carrierFrequency = 2e9;                           % 载波频率为2GHz，S波段
% prm.lambda = prm.lightSpeed/prm.carrierFrequency;     % 计算波长
% prm.nTimeSamples = 1;                                 % 时间样本数为1
prm.sigmaPhaseNoise2 = (10*pi/180)^2;                   % 相位噪声为2.55°

% LEO用户端接收参数
prm.nRxAntennas = 1;                                  % 用户天线数量
prm.nLEOUser = 36;                                    % LEO用户数量
prm.snr = 10;                                         % 信噪比 (SNR)

% GEO用户端接收参数
prm.nGroup = 7;                                       % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;                                    % GEO用户数量

% LEO卫星发射机参数
prm.nTxRFchains = prm.nLEOUser;                       % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 1024;                               % 设置卫星发射天线数，默认为1024

% GEO卫星发射机参数
prm.nReflector = 7;
prm.xifit = 1.473;
prm.iternum = 15;
prm.siath = 0.04;                                     %系统间干扰阈值

%H = getDelayCSI(prm);                                % 获取信道矩阵，维度为[天线数×用户数×卫星数]
Monte = 100;
gSE = zeros(5,6);
for i = 1:Monte
    load("channMatrix_Monte_"+num2str(i)+".mat","Hlg","Hll","Hgg","Hgl");
    Hl = Hll(:,:,1:4);
    Hg = Hgg;
    Hlg = Hlg(:,:,1:4);                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    
    % tic
    Wg = NEPvLSE(prm,Hgg,'LDD');
    
    Wl1 = DiFP_ADMM(prm,Hl,Hlg);
    Wl2 = CFP_ADMM(prm,Hl,Hlg);
    Wl3 = NCFP_ADMM(prm,Hl,Hlg);
    Wl4 = DiFP_NoSIA(prm,Hl);
    Wl5 = CFP_NoSIA(prm,Hl);
    Wl6 = NCFP_NoSIA(prm,Hl);
    % toc
    
    lgint1 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl1),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint2 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl2),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint3 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl3),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint4 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl4),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint5 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl5),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint6 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl6),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    [gminSE1,gRate1,gSE1] = getGeoRate(prm,Hg,Wg,lgint1,0:5:20);
    [gminSE2,gRate2,gSE2] = getGeoRate(prm,Hg,Wg,lgint2,0:5:20);
    [gminSE3,gRate3,gSE3] = getGeoRate(prm,Hg,Wg,lgint3,0:5:20);
    [gminSE4,gRate4,gSE4] = getGeoRate(prm,Hg,Wg,lgint4,0:5:20);
    [gminSE5,gRate5,gSE5] = getGeoRate(prm,Hg,Wg,lgint5,0:5:20);
    [gminSE6,gRate6,gSE6] = getGeoRate(prm,Hg,Wg,lgint6,0:5:20);
    
    gSE = gSE + [gSE1,gSE2,gSE3,gSE4,gSE5,gSE6];
end
gSE = gSE/Monte;
createfigure2(gSE);

function createfigure2(YMatrix1)
    %CREATEFIGURE(X1, YMatrix1)
    %  X1:  plot x 数据的向量
    %  YMATRIX1:  plot y 数据的矩阵
    
    %  由 MATLAB 于 15-May-2025 22:23:58 自动生成
    
    % 创建 figure
    figure1 = figure;
    
    % 创建 axes
    axes1 = axes('Parent',figure1);
    hold(axes1,'on');
    
    % 使用 plot 的矩阵输入创建多个 line 对象
    plot1 = plot(YMatrix1,'Parent',axes1);
    set(plot1(1),'DisplayName','DiFP-ADMM','Marker','square');
    set(plot1(2),'DisplayName','CFP-ADMM','Marker','v');
    set(plot1(3),'DisplayName','NCFP-ADMM','Marker','x');
    set(plot1(4),'DisplayName','DiFP-NoSIA','Marker','o');
    set(plot1(5),'DisplayName','CFP-NoSIA','Marker','diamond');
    set(plot1(6),'DisplayName','NCFP-NoSIA','Marker','pentagram');
    
    % 创建 ylabel
    ylabel({'GEO Sum Rate (bps/Hz)'});
    
    % 创建 xlabel
    xlabel({'SNR'});
    
    box(axes1,'on');
    grid(axes1,'on');
    hold(axes1,'off');
    % 设置其余坐标区属性
    set(axes1,'GridAlpha',0.1,'XTickLabel',{'0','2.5','5','7.5','10','12.5','15','17.5','20'});
    % 创建 legend
    legend1 = legend(axes1,'show');
    set(legend1,'Location','northwest');
end
