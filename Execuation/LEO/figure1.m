clear all;
clc;

prm.nSatellites = 4;                                  % 卫星数量
prm.sigmaPhaseNoise2 = (10*pi/180)^2;                 % 相位噪声为2.55°
prm.nRxAntennas = 1;                                  % 用户天线数量
prm.nLEOUser = 36;                                    % LEO用户数量
prm.snr = 10;                                         % 信噪比 (SNR)
prm.nGroup = 7;                                       % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;                                    % GEO用户数量
prm.nTxRFchains = 37;                       % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 1024;                               % 设置卫星发射天线数，默认为1024
prm.nReflector = 7;
prm.xifit = 1.473;
prm.iternum = 15;
prm.siath = 0.1;                                      %系统间干扰阈值

%% 绘制LEO系统速率随SNR的变化
Monte = 100;
lSE = zeros(5,6);
parfor i = 1:Monte
    disp(i);
    chann = load("20LEO_36LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll(:,:,1:4);
    Hg = chann.Hgg;
    Hlg = chann.Hlg(:,:,1:4);                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    Hgl = chann.Hgl;
    
    Wg = NEPvLSE(prm,Hg,'LDD');
    
    Wl1 = DiFP_NoSIA(prm,Hl);
    Wl2 = CFP_NoSIA(prm,Hl);
    Wl3 = NCFP_NoSIA(prm,Hl);
    Wl4 = DiFP_ADMM(prm,Hl,Hlg);
    Wl5 = CFP_ADMM(prm,Hl,Hlg);
    Wl6 = NCFP_ADMM(prm,Hl,Hlg);
    
    glint = vec(pagenorm(pagemtimes(repmat(Wg',[1,1,prm.nLEOUser]),permute(Hgl,[1,3,2]))).^2);  % 计算GEO系统对LEO系统的干扰
    [lRate1,lSE1] = getLeoRate(prm,Hl,Wl1,glint,0:5:20);
    [lRate2,lSE2] = getLeoRate(prm,Hl,Wl2,glint,0:5:20);
    [lRate3,lSE3] = getLeoRate(prm,Hl,Wl3,glint,0:5:20);
    [lRate4,lSE4] = getLeoRate(prm,Hl,Wl4,glint,0:5:20);
    [lRate5,lSE5] = getLeoRate(prm,Hl,Wl5,glint,0:5:20);
    [lRate6,lSE6] = getLeoRate(prm,Hl,Wl6,glint,0:5:20);
    
    lSE = lSE + [lSE1;lSE2;lSE3;lSE4;lSE5;lSE6].';
end
lSE = lSE/Monte;
createfigure1(lSE);


function createfigure1(YMatrix1)
    %CREATEFIGURE(YMatrix1)
    %  YMATRIX1:  plot y 数据的矩阵
    %  由 MATLAB 于 15-May-2025 21:52:32 自动生成
    
    % 创建 figure
    figure('OuterPosition',[745.8 244.2 574.4 508.8]);

    % 创建 axes
    axes1 = axes;
    hold(axes1,'on');
    
    % 使用 plot 的矩阵输入创建多个 line 对象
    plot1 = plot(YMatrix1);
    set(plot1(1),'DisplayName','DiFP-NoSIA','Marker','square');
    set(plot1(2),'DisplayName','CFP-NoSIA','Marker','diamond');
    set(plot1(3),'DisplayName','NCFP-NoSIA','Marker','*');
    set(plot1(4),'DisplayName','DiFP-ADMM','Marker','v','Color',[0.494117647058824 0.184313725490196 0.556862745098039]);
    set(plot1(5),'DisplayName','CFP-ADMM','Marker','o','Color',[0.466666666666667 0.674509803921569 0.188235294117647]);
    set(plot1(6),'DisplayName','NCFP-ADMM','Marker','pentagram','Color',[0.0588235294117647 1 1]);
    
    % 创建 ylabel
    ylabel({'LEO Sum Rate (bps/Hz)'});
    
    % 创建 xlabel
    xlabel({'SNR'});
    
    box(axes1,'on');
    grid(axes1,'on');
    hold(axes1,'off');
    % 设置其余坐标区属性
    set(axes1,'GridAlpha',0.1,'XTickLabel',{'0','2.5','5','7.5','10','12.5','15','17.5','20'});
    % 创建 legend
    legend(axes1,'show','Location','northwest');
end
