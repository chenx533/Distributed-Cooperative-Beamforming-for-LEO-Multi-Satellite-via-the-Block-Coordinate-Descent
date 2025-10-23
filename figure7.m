% DiFP-NoSIA的频谱效率随外层FP迭代次数的变化
clear all;
clc;

Monte = 100;

prm.nSatellites = 40;                                   % 卫星数量
prm.sigmaPhaseNoise2 = (0*pi/180)^2;                   % 算法设定的相位噪声为15°
prm.phaseNoise = 0;
prm.nRxAntennas = 1;                                    % 用户天线数量
prm.nLEOUser = 120;                                      % LEO用户数量
prm.snr = 10;                                           % 信噪比 (SNR)
prm.nGroup = 7;                                         % GEO多播组数量
prm.nUserPerGroup = 5;                                  % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;            % GEO用户数量
prm.nTxRFchains = 37;                                   % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 1024;                                  % 设置卫星发射天线数，默认为1024
prm.nReflector = 7;
prm.xifit = 1.473;
prm.siath = 0.1;
prm.sigmaHlgError2 = 0.00025;                           % LEO-GU信道误差水平
prm.iterNumDiFP = 16;
SE = zeros(prm.iterNumDiFP+1,5,length(Monte));

foldername = num2str(prm.nSatellites)+"LEO_"+num2str(prm.nLEOUser)+"LU_35GU_7_5";

prm = repmat(prm,5);
prm(1).phaseNoise = 0*pi/180;
prm(1).sigmaPhaseNoise2 = (0*pi/180)^2;                   % 相位噪声为0°
prm(2).phaseNoise = 15*pi/180;
% 鲁棒设计
prm(2).sigmaPhaseNoise2 = (15*pi/180)^2;                   % 相位噪声为0°
prm(3).phaseNoise = 15*pi/180;
prm(3).sigmaPhaseNoise2 = (0*pi/180)^2;                   % 相位噪声为0°
prm(4).phaseNoise = 45*pi/180;
% 鲁棒设计
prm(4).sigmaPhaseNoise2 = (45*pi/180)^2;                   % 相位噪声为0°
prm(5).phaseNoise = 45*pi/180;
prm(5).sigmaPhaseNoise2 = (0*pi/180)^2;                   % 相位噪声为0°


C = parallel.pool.Constant(prm);
parfor i = 1:Monte
    disp(i);
    chann = load(foldername+"/channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll;
    Hlg = chann.Hlg;
    obj = zeros(prm(1).iterNumDiFP+1,5);

    % 完美CSI的情况
    
    [~,record] = DiFP_NoSIA(prm(1),Hl);
    obj(:,1) = record;


    % 计算CSI带10°相噪的情况
    % 鲁棒设计
    [~,record] = DiFP_NoSIA(prm(2),Hl);
    obj(:,2) = record;
    % 非鲁棒设计
    [~,record] = DiFP_NoSIA(prm(3),Hl);
    obj(:,3) = record;

    % 计算CSI带20°相噪的情况
    % 鲁棒设计
    [~,record] = DiFP_NoSIA(prm(4),Hl);
    obj(:,4) = record;
    % 非鲁棒设计
    [~,record] = DiFP_NoSIA(prm(5),Hl);
    obj(:,5) = record;

    SE(:,:,i) = obj;
end

SE = sum(SE,3)/Monte;
createfigure3(0:1:16,SE);

%% 绘制收敛性能图
function createfigure3(X1, YMatrix1)
    %CREATEFIGURE(X1, YMatrix1)
    %  X1:  plot x 数据的向量
    %  YMATRIX1:  plot y 数据的矩阵
    
    %  由 MATLAB 于 17-May-2025 11:29:03 自动生成
    
    % 创建 figure
    figure1 = figure('OuterPosition',[977 239.4 574.4 508.8]);
    
    % 创建 axes
    axes1 = axes('Parent',figure1);
    hold(axes1,'on');
    
    % 使用 plot 的矩阵输入创建多个 line 对象
    plot1 = plot(X1,YMatrix1,'Parent',axes1);
    set(plot1(1),'DisplayName','No Phase Perturbations','Marker','.');
    set(plot1(2),'DisplayName','Statistical CSI, $\varsigma = 10^{\circ}$','Marker','o','LineStyle','-');
    set(plot1(3),'DisplayName','Non-Robust, $\varsigma = 10^{\circ}$','Marker','o','LineStyle','--');
    set(plot1(4),'DisplayName','Statistical CSI, $\varsigma = 25^{\circ}$','Marker','diamond','LineStyle','-');
    set(plot1(5),'DisplayName','Non-Robust, $\varsigma = 25^{\circ}$','Marker','diamond','LineStyle','--');
    
    % 创建 ylabel
    ylabel({'Sum Rate (bps/Hz)'});
    
    % 创建 xlabel
    xlabel({'Iteration number'});
    
    box(axes1,'on');
    grid(axes1,'on');
    hold(axes1,'off');
    % 设置其余坐标区属性
    set(axes1,'GridAlpha',0.4,'GridLineStyle',':');
    % 创建 legend
    legend1 = legend(axes1,'show');
    set(legend1,'Position',[0.647023807241803 0.206507933783153 0.228214288984026 0.12619047891526],'Interpreter','latex');
end