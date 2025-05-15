clear all;
clc;

rng(78);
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

%H = getDelayCSI(prm);                                % 获取信道矩阵，维度为[天线数×用户数×卫星数]
Monte = 2;
lSE = zeros(5,6);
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
    
    %lgint = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl1),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    glint = vec(pagenorm(pagemtimes(repmat(Wg',[1,1,prm.nLEOUser]),permute(Hgl,[1,3,2]))).^2);  % 计算GEO系统对LEO系统的干扰
    [lRate1,lSE1] = getLeoRate(prm,Hl,Wl1,glint,0:5:20);
    [lRate2,lSE2] = getLeoRate(prm,Hl,Wl2,glint,0:5:20);
    [lRate3,lSE3] = getLeoRate(prm,Hl,Wl3,glint,0:5:20);
    [lRate4,lSE4] = getLeoRate(prm,Hl,Wl4,glint,0:5:20);
    [lRate5,lSE5] = getLeoRate(prm,Hl,Wl5,glint,0:5:20);
    [lRate6,lSE6] = getLeoRate(prm,Hl,Wl6,glint,0:5:20);
    %[gminSE,gRate,gSE] = getGeoRate(prm,Hg,Wg,lgint,prm.snr);
    
    lSE = lSE + [lSE1;lSE2;lSE3;lSE4;lSE5;lSE6].';
end
lSE = lSE/Monte;
figure(1)
plot(0:5:20,lSE);
legend('DiFP-ADMM','CFP-ADMM','NCFP-ADMM','DiFP-NoSIA','CFP-NoSIA','NCFP-NoSIA',Location='northwest');


% 
% tic
% Wl = NCFP_ADMM(prm,Hl,Hlg);
% toc
