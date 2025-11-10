%% figureC_1.m这个脚本用于评估六种LEO算法在异构系统中的表现，x轴为SNR，y轴为LEO系统的和速率
% 打开DiFP-NoSIA算法和CFP-NoSIA算法的代码，确保FP外层迭代采用阈值控制循环
% 运行方法：
% 测试运行——将Monte参数改为1, parfor改为for，点击运行并等待出图即可
% 蒙特卡洛运行——将Monte参数改为100, for改为parfor，点击运行并等待出图即可

clear all;
clc;

prm.nSatellites = 20;                                 % LEO卫星数量
prm.nLEOUser = 36;                                    % LEO用户数量
prm.nTxRFchains = 37;                                 % 设置LEO卫星发射机射频链路数
prm.leoPt = prm.nLEOUser;                             % 每LEO卫星的发射功率上限
prm.leosnr = 10;                                      % LEO系统信噪比 (SNR)
prm.siaTh = 0.15;                                     % 系统间干扰阈值
prm.leoPnVar = (10*pi/180)^2;                         % LEO波束成形算法设定相位噪声为 15°
prm.leoPN = 10*pi/180;                                % CSI 信道相位噪声为 15°
prm.HlgErrVar = 1e-4;                                 % LEO-GU 信道误差水平
prm.iterNumDiFP = 15;                                 % LEO分布式算法迭代次数

prm.nReflector = 7;                                   % GEO反射面天线数量
prm.nGroup = prm.nReflector;                          % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % GEO用户数量
prm.xifit = 1;                                    % DVB-S2X速率拟合参数
prm.qosth = 4;                                        % QoS速率阈值
prm.geoPt = 2;                                        % 功率上限
prm.geosnr = 10;                                      % GEO系统信噪比
prm.geoPnVar = (15*pi/180)^2;                         % GEO波束成形算法设定相位噪声为 15°
prm.geoPN = 15*pi/180;                                % Hgg信道相位噪声为 15°
prm.iterNumNEPv = 15;                                 % 算法外层迭代次数

SNRdB = 0:2:20;
%% 绘制LEO系统速率随SNR的变化
Monte = 100;
lSE = zeros(length(SNRdB),6);
parfor i = 1:Monte
    disp(i);
    chann = load(num2str(prm.nSatellites)+"LEO_36LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll;
    Hg = chann.Hgg;
    Hlg = chann.Hlg;                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    Hgl = chann.Hgl;
    
    Wg = NEPvLSE(prm,Hg);
    
    Wl1 = DiFP_NoSIA(prm,Hl,"loop","Threshold");
    Wl2 = CFP_NoSIA(prm,Hl,"loop","Threshold");
    Wl3 = NCFP_NoSIA(prm,Hl);
    Wl4 = DiFP_ADMM(prm,Hl,Hlg);
    Wl5 = CFP_ADMM(prm,Hl,Hlg);
    Wl6 = NCFP_ADMM(prm,Hl,Hlg);
    
    glint = vec(pagenorm(pagemtimes(repmat(Wg',[1,1,prm.nLEOUser]),permute(Hgl,[1,3,2]))).^2);  % 计算GEO系统对LEO系统的干扰
    [lSE1,lRate1] = getLeoRate(Hl,Wl1,SNRdB,"interference",glint);
    [lSE2,lRate2] = getLeoRate(Hl,Wl2,SNRdB,"interference",glint);
    [lSE3,lRate3] = getLeoRate(Hl,Wl3,SNRdB,"interference",glint);
    [lSE4,lRate4] = getLeoRate(Hl,Wl4,SNRdB,"interference",glint);
    [lSE5,lRate5] = getLeoRate(Hl,Wl5,SNRdB,"interference",glint);
    [lSE6,lRate6] = getLeoRate(Hl,Wl6,SNRdB,"interference",glint);
    
    lSE = lSE + [lSE1;lSE2;lSE3;lSE4;lSE5;lSE6].';
end
avelSE = lSE/Monte;
save Results/autosave/figureC_1.mat;
figC_1 = createfigure1(avelSE);
savefig(figC_1,'Results/autosave/figureC_1.fig');

function figure1 = createfigure1(YMatrix1)
    %CREATEFIGURE(YMatrix1)
    %  YMATRIX1:  plot y 数据的矩阵
    %  由 MATLAB 于 15-May-2025 21:52:32 自动生成
    
    % 创建 figure
    figure1 = figure('OuterPosition',[745.8 244.2 574.4 508.8]);

    % 创建 axes
    axes1 = axes;
    hold(axes1,'on');
    
    % 使用 plot 的矩阵输入创建多个 line 对象
    plot1 = plot(0:2:20,YMatrix1);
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
    set(axes1,'GridAlpha',0.1);
    % 创建 legend
    legend(axes1,'show','Location','northwest');
end
