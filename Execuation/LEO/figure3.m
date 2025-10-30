clear all;
clc;

prm.nSatellites = 4;                                    % 卫星数量
prm.sigmaPhaseNoise2 = (10*pi/180)^2;                   % 相位噪声为2.55°
prm.nRxAntennas = 1;                                    % 用户天线数量
prm.nLEOUser = 36;                                      % LEO用户数量
prm.snr = 10;                                           % 信噪比 (SNR)
prm.nGroup = 7;                                         % GEO多播组数量
prm.nUserPerGroup = 5;                                  % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;            % GEO用户数量
prm.nTxRFchains = prm.nLEOUser;                         % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 1024;                                 % 设置卫星发射天线数，默认为1024
prm.nReflector = 7;                                     % GEO天线数量
prm.xifit = 1.473;                                      % GEO多播组MODCOD系数
prm.iternum = 15;                                       % GEO多播波束成形算法迭代次数
prm.siath = 0.04;                                       % 系统间干扰阈值

%% 绘制LEO对不同GEO多播组干扰性能的柱状图
th = [0.04,0.01,0.1];
maxInt = zeros(7,3);
aveInt = zeros(7,3);
for i = 1:length(th)
    load("channMatrix_Monte_1.mat","Hlg","Hll","Hgg","Hgl");
    prm.siath = th(i);
    Hl = Hll(:,:,1:4);
    Hg = Hgg;
    Hlg = Hlg(:,:,1:4);                                 % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    
    Wg = NEPvLSE(prm,Hgg,'LDD');
    Wl = DiFP_ADMM(prm,Hl,Hlg);
    
    lgint = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]);
    maxInt(:,i) = max(lgint);
    aveInt(:,i) = mean(lgint);
end
createfigure5(maxInt,aveInt);


function createfigure5(ymatrix1,YMatrix2)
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
