clear all;
clc;

prm.nSatellites = 20;                                 % 卫星数量
prm.nLEOUser = 36;                                    % LEO用户数量
prm.nTxRFchains = 37;                                 % 设置卫星发射机射频链路数，与用户数相同
prm.leoPt = prm.nLEOUser;                             % 每LEO卫星的发射功率上限
prm.leosnr = 10;                                      % 信噪比 (SNR)
prm.siaTh = 0.15;                                     %系统间干扰阈值
prm.leoPnVar = (10*pi/180)^2;                 % 相位噪声为2.55°
prm.leoPN = 10*pi/180;
prm.HlgErrVar = 1e-4;                        % LEO-GU 信道误差水平
prm.iterNumDiFP = 15;                                 % LEO分布式算法迭代次数

prm.nReflector = 7;
prm.nGroup = prm.nReflector;                                       % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % GEO用户数量
prm.xifit = 1;
prm.qosth = 4;                                        % QoS速率阈值
prm.geoPt = 2;                                        % 功率上限
prm.geosnr = 10;                                      % GEO系统信噪比
prm.geoPnVar = (15*pi/180)^2;                         % GEO波束成形算法设定相位噪声为 15°
prm.geoPN = 15*pi/180;                                % Hgg信道相位噪声为 15°
prm.iterNumNEPv = 15;                                 % 算法外层迭代次数

SNRdB = 0:2:20;

%% 绘制GEO系统速率随SNR的变化
Monte = 1;
gSE = zeros(length(SNRdB),7);
for i = 1:Monte
    disp(i);
    chann = load(num2str(prm.nSatellites)+"LEO_36LU_GU_7_5_54dBi/channMatrix_Monte_"+num2str(i)+".mat");%20LEO_36LU_35GU_7_5/
    Hl = chann.Hll;
    Hg = chann.Hgg;
    Hlg = chann.Hlg;                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改

    Wg = NEPvLSE(prm,Hg);
    
    Wl1 = DiFP_ADMM(prm,Hl,Hlg);
    Wl2 = CFP_ADMM(prm,Hl,Hlg);
    Wl3 = NCFP_ADMM(prm,Hl,Hlg);
    Wl4 = DiFP_NoSIA(prm,Hl);
    Wl5 = CFP_NoSIA(prm,Hl);
    Wl6 = NCFP_NoSIA(prm,Hl);
    
    lgint1 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl1),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint2 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl2),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint3 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl3),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint4 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl4),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint5 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl5),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';
    lgint6 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl6),2,2).^2,3),[prm.nUserPerGroup,prm.nGroup]).';

    [gminSE1,gRate1,gSE1] = getGeoRate(prm,Hg,Wg,SNRdB,"interference",lgint1);
    [gminSE2,gRate2,gSE2] = getGeoRate(prm,Hg,Wg,SNRdB,"interference",lgint2);
    [gminSE3,gRate3,gSE3] = getGeoRate(prm,Hg,Wg,SNRdB,"interference",lgint3);
    [gminSE4,gRate4,gSE4] = getGeoRate(prm,Hg,Wg,SNRdB,"interference",lgint4);
    [gminSE5,gRate5,gSE5] = getGeoRate(prm,Hg,Wg,SNRdB,"interference",lgint5);
    [gminSE6,gRate6,gSE6] = getGeoRate(prm,Hg,Wg,SNRdB,"interference",lgint6);
    [gminSE7,gRate7,gSE7] = getGeoRate(prm,Hg,Wg,SNRdB);
    
    gSE = gSE + [gSE1,gSE2,gSE3,gSE4,gSE5,gSE6,gSE7];
end
gSE = gSE/Monte;
save Results/autosave/figureC_2.mat;
figC_2 = createfigure2(gSE);
savefig(figC_2,'Results/autosave/figureC_2.fig');

function figure1 = createfigure2(YMatrix1)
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
    plot1 = plot(0:2:20,YMatrix1,'Parent',axes1);
    set(plot1(1),'DisplayName','DiFP-ADMM','Marker','square');
    set(plot1(2),'DisplayName','CFP-ADMM','Marker','v');
    set(plot1(3),'DisplayName','NCFP-ADMM','Marker','x');
    set(plot1(4),'DisplayName','DiFP-NoSIA','Marker','o');
    set(plot1(5),'DisplayName','CFP-NoSIA','Marker','diamond');
    set(plot1(6),'DisplayName','NCFP-NoSIA','Marker','pentagram');
    set(plot1(7),'DisplayName','No LEO Interference','Marker','none','LineStyle','--');
    
    % 创建 ylabel
    ylabel({'GEO Sum Rate (bps/Hz)'});
    
    % 创建 xlabel
    xlabel({'SNR'});
    
    box(axes1,'on');
    grid(axes1,'on');
    hold(axes1,'off');
    % 设置其余坐标区属性
    set(axes1,'GridAlpha',0.1);
    % 创建 legend
    legend1 = legend(axes1,'show');
    set(legend1,'Location','northwest');
end
