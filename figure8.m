% 不同卫星簇/星座下频谱效率性能随用户数的变化情况
clear all;
clc;

Monte = 100;

prm.sigmaPhaseNoise2 = (0*pi/180)^2;                   % 算法设定的相位噪声为15°
prm.phaseNoise = 0;
prm.nRxAntennas = 1;                                    % 用户天线数量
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
    chan = load("5LEO_120LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 5星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,1) = getLeoRate(Hll,W,prm.snr);
    end

    % 20星簇
    chan = load("20LEO_120LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 20星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,2) = getLeoRate(Hll,W,prm.snr);
    end
    
    % 40星座
    chan = load("40LEO_120LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 40星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,3) = getLeoRate(Hll,W,prm.snr);
    end

    % 90星座
    chan = load("90LEO_120LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 90星导入完成")
    for u = 1:L
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,4) = getLeoRate(Hll,W,prm.snr);
    end
    
    % 256星座
    chan = load("256LEO_120LU_35GU_7_5/channMatrix_Monte_"+num2str(i)+".mat","Hll");
    disp("进程"+ num2str(i)+": 256星导入完成")
    for u = 1:L
        disp(u);
        Hll = chan.Hll(:,ind{u},:);
        W = DiFP_NoSIA(prm,Hll);
        rate(u,5) = getLeoRate(Hll,W,prm.snr);
    end
    SE(:,:,i) = rate;
end
SE = sum(SE,3)/Monte;