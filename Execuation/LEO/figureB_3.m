%% figureB_3.m DiFP-NoSIA/CFP-NoSIA的CPU运行时间随卫星数以及用户数的变化
% 运行方法：
% 测试运行——将Monte参数改为1, parfor改为for，点击运行并等待保存工作区即可
% 蒙特卡洛运行——将Monte参数改为100, for改为parfor，点击运行并等待保存工作区即可
%
% tips：该脚本不涉及GEO系统，使用的是5星簇/20星簇/40星座/90星座/256星座的场景

clear all;
clc;

Monte = 100;

prm.leoPnVar = (0*pi/180)^2;                   % 算法设定的相位噪声为15°
prm.leoPN = 0;
prm.leosnr = 10;                                           % 信噪比 (SNR)
prm.nTxRFchains = 37;                                   % 设置卫星发射机射频链路数，与用户数相同
prm.iterNumDiFP = 2;

Usernumlist = 15:15:120;                                % 仿真用户数从15到120
L = length(Usernumlist);
S = length([5 20 40 90 256]);
time_DiFP = zeros(L,S,length(Monte));
time_CFP = zeros(L,S,length(Monte));

ind = cell(L,1);
for u = 1:L
    ind{u} = randperm(120,Usernumlist(u));
end

parallel.pool.Constant(prm);
parallel.pool.Constant(ind);

for i = 1:Monte
    disp(i);

    ditime = zeros(length(Usernumlist),S);
    ctime = zeros(length(Usernumlist),S);
    % 5星簇
    chan = load("5LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 5星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        tic;W = DiFP_NoSIA(prm,Hll);ditime(u,1)=toc;
        tic;W = CFP_NoSIA(prm,Hll);ctime(u,1)=toc;
    end

    % 20星簇
    chan = load("20LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 20星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        tic;W = DiFP_NoSIA(prm,Hll);ditime(u,2)=toc;
        tic;W = CFP_NoSIA(prm,Hll);ctime(u,2)=toc;
    end
    
    % 40星座
    chan = load("40LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 40星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        tic;W = DiFP_NoSIA(prm,Hll);ditime(u,3)=toc;
        tic;W = CFP_NoSIA(prm,Hll);ctime(u,3)=toc;
    end

    % 90星座
    chan = load("90LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 90星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        tic;W = DiFP_NoSIA(prm,Hll);ditime(u,4)=toc;
        tic;W = CFP_NoSIA(prm,Hll);ctime(u,4)=toc;
    end
    
    % 256星座
    chan = load("256LEO_120LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 256星导入完成")
    for u = 1:L
        disp(u);
        Hll = chan.Hll(:,ind{u},:);
        tic;W = DiFP_NoSIA(prm,Hll);ditime(u,5)=toc;
        tic;W = CFP_NoSIA(prm,Hll);ctime(u,5)=toc;
    end
    time_DiFP(:,:,i) = ditime;
    time_CFP(:,:,i) = ctime;
end

ave_time_DiFP = sum(time_DiFP,3)/Monte;
ave_time_CFP = sum(time_CFP,3)/Monte;
save Results/autosave/figureB_3.mat;

figure;bar3(ave_time_DiFP);
figure;bar3(ave_time_CFP);
