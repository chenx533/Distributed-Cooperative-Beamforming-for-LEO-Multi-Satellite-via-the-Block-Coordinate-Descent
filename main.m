clear all;
clc;

rng(78)
% prm.earthRadius = physconst('EarthRadius');           % 地球半径
% prm.lightSpeed = physconst('LightSpeed');             % 光速
% prm.startTime = datetime(2023,10,8,12,00,0);          % 起始时间为2023年10月8日12:00:00 UTC
% prm.stopTime = datetime(2023,10,9,13,00,0);           % 结束时间为2023年10月9日13:00:00 UTC
% prm.observeTime = datetime(2023,10,8,14,32,38);       % 观测时间为2023年10月8日14:32:38 UTC
% prm.satSpeed = 7562.2;                                % 卫星运行速度为7562.2m/s
% prm.satHeight = 600000;                               % 卫星轨道高度为600km
prm.nSatellites = 256;                                    % 卫星数量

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
% prm.sigmaHllError2 = 0.001;                           % LEO-LU信道误差水平
prm.sigmaPhaseNoise2 = (15*pi/180)^2;                   % 相位噪声为10°
prm.phaseNoise = 15*pi/180;
prm.sigmaHlgError2 = 0.0025;                           % LEO-GU信道误差水平                              

% LEO用户端接收参数
prm.nRxAntennas = 1;                                  % 用户天线数量
prm.nLEOUser = 120;                                    % LEO用户数量
prm.snr = 10;                                         % 信噪比 (SNR)

% GEO用户端接收参数
prm.nGroup = 7;                                       % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % GEO用户数量

% LEO卫星发射机参数
prm.nTxRFchains = 12;                       % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 400;                               % 设置卫星发射天线数，默认为1024

% GEO卫星发射机参数
prm.nReflector = 7;
prm.xifit = 1.473;
prm.iternum = 15;
prm.siath = 0.1;

load("256LEO_120LU_35GU_7_5/channMatrix_Monte_1.mat","Hlg","Hll","Hgg","Hgl");
Hl = Hll(:,:,:);
Hg = Hgg;
Hlg = Hlg(:,:,:);                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改

Wg = NEPvLSE(prm,Hgg,'LDD');
% tic;
% Wl = DiFP_ADMM(prm,Hl,Hlg);
% toc;
% tic
% Wl = CFP_NoSIA(prm,Hl);
% toc

tic
Wl = DiFP_NoSIA(prm,Hl);
toc

lgint = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
glint = vec(pagenorm(pagemtimes(repmat(Wg',[1,1,prm.nLEOUser]),permute(Hgl,[1,3,2]))).^2);  % 计算GEO系统对LEO系统的干扰
[lRate,lSE] = getLeoRate(prm,Hl,Wl,zeros(size(glint)),0:5:20);
[gminSE,gRate,gSE] = getGeoRate(prm,Hg,Wg,lgint,prm.snr);
