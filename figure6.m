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
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % GEO用户数量

% LEO卫星发射机参数
prm.nTxRFchains = prm.nLEOUser;                       % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 1024;                               % 设置卫星发射天线数，默认为1024

% GEO卫星发射机参数
prm.nReflector = 7;
prm.xifit = 1.473;
prm.iternum = 15;
prm.siath = 0.04;                                     %系统间干扰阈值

th = [0.04,0.01,0.1];
maxInt = zeros(7,3);
aveInt = zeros(7,3);
for i = 1:length(th)
    load("channMatrix_Monte_1.mat","Hlg","Hll","Hgg","Hgl");
    prm.siath = th(i);
    Hl = Hll(:,:,1:4);
    Hg = Hgg;
    Hlg = Hlg(:,:,1:4);                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    
    % tic
    Wg = NEPvLSE(prm,Hgg,'LDD');
    Wl = DiFP_ADMM(prm,Hl,Hlg);
    %Wl = DiFP_NoSIA(prm,Hl);
    % toc
    
    lgint = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]);
    maxInt(:,i) = max(lgint);
    aveInt(:,i) = mean(lgint);
end
createfigure6(maxInt,aveInt);


function createfigure6(ymatrix1,YMatrix2)
    %CREATEFIGURE(ymatrix1, XMatrix1, YMatrix2)
    %  YMATRIX1:  bar 矩阵数据
    %  XMATRIX1:  plot x 数据的矩阵
    %  YMATRIX2:  plot y 数据的矩阵
    
    %  由 MATLAB 于 16-May-2025 15:24:14 自动生成
    
    % 创建 figure
    figure('OuterPosition',[1054.6 325.8 574.4 508.8]);
    
    % 创建 axes
    axes1 = axes;
    hold(axes1,'on');
    
    % 使用 bar 的矩阵输入创建多行
    bar1 = bar(ymatrix1,'EdgeColor','none');
    set(bar1(1),'DisplayName','Maxmimum, $\rho = 0.04$','FaceColor',[0.505882352941176 0.741176470588235 0.901960784313726]);
    set(bar1(2),'DisplayName','Maxmimum, $\rho = 0.01$','FaceColor',[0.92156862745098 0.611764705882353 0.47843137254902]);
    set(bar1(3),'DisplayName','Maxmimum, $\rho = 0.1$','FaceColor',[0.96078431372549 0.843137254901961 0.576470588235294],'BarWidth',0.9);
    
    XMatrix1 = zeros(7,3);
    XMatrix1(:,1) = (1:7)-0.23;
    XMatrix1(:,2) = 1:7;
    XMatrix1(:,3) = (1:7)+0.23;
    
    % 使用 plot 的矩阵输入创建多个 line 对象
    plot1 = plot(XMatrix1,YMatrix2,'MarkerSize',5,'LineWidth',1,'LineStyle',':');
    set(plot1(1),'DisplayName','Average, $\rho = 0.04$','MarkerFaceColor',[0 0.447058823529412 0.741176470588235],'MarkerEdgeColor',[0 0.450980392156863 0.741176470588235],...
        'Marker','square','Color',[0 0.450980392156863 0.741176470588235]);
    set(plot1(2),'DisplayName','Average, $\rho = 0.01$','MarkerFaceColor',[0.850980392156863 0.329411764705882 0.101960784313725],'MarkerEdgeColor',[0.850980392156863 0.325490196078431 0.0980392156862745],...
        'Marker','>','Color',[0.850980392156863 0.329411764705882 0.101960784313725]);
    set(plot1(3),'DisplayName','Average, $\rho = 0.1$','MarkerFaceColor',[0.635294117647059 0.0784313725490196 0.184313725490196],'MarkerEdgeColor',[0.63921568627451 0.0784313725490196 0.180392156862745],...
        'Marker','diamond','Color',[0.63921568627451 0.0784313725490196 0.180392156862745]);
    
    % 创建 ylabel
    ylabel({'Interference level'});
    
    % 创建 xlabel
    xlabel({'GEO User Group Index'});
    
    % 取消以下行的注释以保留坐标区的 X 范围
    xlim(axes1,[0.488888888888889 7.51111111111111]);
    % 取消以下行的注释以保留坐标区的 Y 范围
    ylim(axes1,[-0.000350569675723 0.104]);
    box(axes1,'on');
    hold(axes1,'off');
    % 设置其余坐标区属性
    set(axes1,'GridAlpha',0.08,'GridLineWidth',0.1,'XGrid','on','XTick',[1 2 3 4 5 6 7],'YGrid','on','YMinorTick','on');
    % 创建 legend
    legend1 = legend(axes1,'show');
    set(legend1,'Position',[0.169639026697586 0.481031773249311 0.294412454276041 0.221190481095086],'Interpreter','latex');
end
