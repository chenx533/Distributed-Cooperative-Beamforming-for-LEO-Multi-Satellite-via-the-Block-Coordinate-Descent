%% figureB_2.m 评估 DiFP-NoSIA 算法在不同卫星不同用户数量下的可扩展性
% 运行方法：
% 测试运行——将Monte参数改为1, parfor改为for，点击运行并等待出图即可
% 蒙特卡洛运行——将Monte参数改为100, for改为parfor，点击运行并等待出图即可
%
% tips：该脚本不涉及GEO系统，使用的是5星簇/20星簇/40星座/90星座/256星座的场景

clear all;
clc;

Monte = 100;

prm.leoPnVar = (0*pi/180)^2;                   % 算法设定的相位噪声为15°
prm.leoPN = 0;
prm.leosnr = 10;                                           % 信噪比 (SNR)
prm.nTxRFchains = 37;                                   % 设置卫星发射机射频链路数，与用户数相同
prm.iterNumDiFP = 16;

Usernumlist = 15:15:120;                                % 仿真用户数从15到120
L = length(Usernumlist);
SE = zeros(L,5,length(Monte));

ind = cell(L,1);
for u = 1:L
    ind{u} = randperm(120,Usernumlist(u));
end

parallel.pool.Constant(prm);
parallel.pool.Constant(ind);

parfor i = 1:Monte
    disp(i);

    rate = zeros(length(Usernumlist),5);
    % 5星簇
    chan = load("5LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 5星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,1) = getLeoRate(Hll,W,prm.leosnr);
    end

    % 20星簇
    chan = load("20LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 20星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,2) = getLeoRate(Hll,W,prm.leosnr);
    end
    
    % 40星座
    chan = load("40LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 40星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,3) = getLeoRate(Hll,W,prm.leosnr);
    end

    % 90星座
    chan = load("90LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 90星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,4) = getLeoRate(Hll,W,prm.leosnr);
    end
    
    % 256星座
    chan = load("256LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 256星导入完成")
    for u = 1:L
        disp(u);
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,5) = getLeoRate(Hll,W,prm.leosnr);
    end
    SE(:,:,i) = rate;
end
aveSE = sum(SE,3)/Monte;
save Results/autosave/figureB_2.mat;

figB_2 = figure;
plot(aveSE);
savefig(figB_2,'Results/autosave/figureB_2.fig');