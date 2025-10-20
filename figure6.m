% 频谱效率随外层FP迭代次数的变化
clear all;
clc;

prm.nSatellites = 20;                                   % 卫星数量
prm.sigmaPhaseNoise2 = (15*pi/180)^2;                   % 相位噪声为10°
prm.nRxAntennas = 1;                                    % 用户天线数量
prm.nLEOUser = 36;                                      % LEO用户数量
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
% prm = repmat(prm,3,1);
% for i=1:length(th)
%     prm(i).sigmaPhaseNoise2 = th(i);
% end

Monte = 1;
prm.iterNumDiFP = 16;
obj = zeros(prm.iterNumDiFP+1,3,length(Monte));
for i = 1:Monte
    chann = load("20LEO_36LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll;
    Hlg = chann.Hlg;

    % 计算1个多播组下的情况
    % prm.nGEOUser = 5;
    % Hlg = chann.Hlg(:,1:5,1:20);                        % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    prm.sigmaPhaseNoise2 = (0*pi/180)^2;                   % 相位噪声为0°
    [~,record] = DiFP_ADMM(prm,Hl,Hlg);
    obj(:,1,i) = record;

    % 计算4个多播组下的情况
    % prm.nGEOUser = 20;
    % Hlg = chann.Hlg(:,1:20,1:20);                       % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    prm.sigmaPhaseNoise2 = (10*pi/180)^2;                   % 相位噪声为0°
    [~,record] = DiFP_ADMM(prm,Hl,Hlg);
    obj(:,2,i) = record;

    % 计算7个多播组下的情况
    % prm.nGEOUser = 35;
    % Hlg = chann.Hlg(:,:,1:20);                          % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    prm.sigmaPhaseNoise2 = (20*pi/180)^2;                   % 相位噪声为0°
    [~,record] = DiFP_ADMM(prm,Hl,Hlg);
    obj(:,3,i) = record;
end

obj = sum(obj,3)/Monte;
createfigure3(0:1:prm.iterNumDiFP,obj);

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
    set(plot1(1),'DisplayName','1 GEO groups','Marker','*');
    set(plot1(2),'DisplayName','4 GEO groups','Marker','o');
    set(plot1(3),'DisplayName','7 GEO groups','Marker','diamond');
    
    % 创建 ylabel
    ylabel({'Objective values'});
    
    % 创建 xlabel
    xlabel({'Iteration number'});
    
    box(axes1,'on');
    grid(axes1,'on');
    hold(axes1,'off');
    % 设置其余坐标区属性
    set(axes1,'GridAlpha',0.4,'GridLineStyle',':');
    % 创建 legend
    legend1 = legend(axes1,'show');
    set(legend1,'Position',[0.647023807241803 0.206507933783153 0.228214288984026 0.12619047891526]);
end