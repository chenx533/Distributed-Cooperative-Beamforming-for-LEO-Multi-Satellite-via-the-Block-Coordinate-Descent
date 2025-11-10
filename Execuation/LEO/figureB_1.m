%% figureB_1.m 评估 DiFP-NoSIA的频谱效率随外层FP迭代次数的变化
% 打开DiFP-NoSIA算法的代码，确保FP外层迭代loop设置为“MaxIteration”模式
% 运行方法：
% 测试运行——将Monte参数改为1, parfor改为for，点击运行并等待出图即可
% 蒙特卡洛运行——将Monte参数改为100, for改为parfor，点击运行并等待出图即可
%
% tips：该脚本不涉及GEO系统，使用的是40星座的场景；运行过后将FP外层迭代改回阈值控制

clear all;
clc;

Monte = 100;

prm.nSatellites = 40;                                   % 卫星数量
prm.leoPnVar = (0*pi/180)^2;                            % 算法设定的相位噪声方差
prm.leoPN = 0;                                          % iCSI设定的相位噪声
prm.nLEOUser = 120;                                     % LEO用户数量
prm.leoPt = prm.nLEOUser;                               % 每LEO卫星的发射功率上限
prm.leosnr = 10;                                        % 信噪比 (SNR)
prm.nTxRFchains = 37;                                   % 设置卫星发射机射频链路数，与用户数相同
prm.iterNumDiFP = 16;
SE = zeros(prm.iterNumDiFP+1,5,length(Monte));

foldername = num2str(prm.nSatellites)+"LEO_"+num2str(prm.nLEOUser)+"LU_GU_7_5";

prm = repmat(prm,5);
prm(1).leoPN = 0*pi/180;
prm(1).leoPnVar = (0*pi/180)^2;                   % 相位噪声为0°
prm(2).leoPN = 15*pi/180;
% 鲁棒设计
prm(2).leoPnVar = (15*pi/180)^2;                   % 相位噪声为0°
prm(3).leoPN = 15*pi/180;
prm(3).leoPnVar = (0*pi/180)^2;                   % 相位噪声为0°
prm(4).leoPN = 45*pi/180;
% 鲁棒设计
prm(4).leoPnVar = (45*pi/180)^2;                   % 相位噪声为0°
prm(5).leoPN = 45*pi/180;
prm(5).leoPnVar = (0*pi/180)^2;                   % 相位噪声为0°


C = parallel.pool.Constant(prm);
parfor i = 1:Monte
    disp(i);
    chann = load(foldername+"/channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll;
    Hlg = chann.Hlg;
    obj = zeros(prm(1).iterNumDiFP+1,5);

    % 完美CSI的情况
    
    [~,record] = DiFP_NoSIA(prm(1),Hl,'iCSIeval',true);
    obj(:,1) = record;


    % 计算CSI带15°相噪的情况
    % 鲁棒设计
    [~,record] = DiFP_NoSIA(prm(2),Hl,'iCSIeval',true);
    obj(:,2) = record;
    % 非鲁棒设计
    [~,record] = DiFP_NoSIA(prm(3),Hl,'iCSIeval',true);
    obj(:,3) = record;

    % 计算CSI带45°相噪的情况
    % 鲁棒设计
    [~,record] = DiFP_NoSIA(prm(4),Hl,'iCSIeval',true);
    obj(:,4) = record;
    % 非鲁棒设计
    [~,record] = DiFP_NoSIA(prm(5),Hl,'iCSIeval',true);
    obj(:,5) = record;

    SE(:,:,i) = obj;
end

ave_SE = sum(SE,3)/Monte;
save Results/autosave/figureB_1.mat;

figB_1 = createfigure3(0:1:16,ave_SE);
savefig(figB_1,'Results/autosave/figureB_1.fig');


%% 绘制收敛性能图
function figure1 = createfigure3(X1, YMatrix1)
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
    set(plot1(2),'DisplayName','Statistical CSI, $\varsigma = 15^{\circ}$','Marker','o','LineStyle','-');
    set(plot1(3),'DisplayName','Non-Robust, $\varsigma = 15^{\circ}$','Marker','o','LineStyle','--');
    set(plot1(4),'DisplayName','Statistical CSI, $\varsigma = 45^{\circ}$','Marker','diamond','LineStyle','-');
    set(plot1(5),'DisplayName','Non-Robust, $\varsigma = 45^{\circ}$','Marker','diamond','LineStyle','--');
    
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