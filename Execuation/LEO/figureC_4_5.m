clear all;
clc;

Monte = 100;
th = 0.01:0.02:0.25;%th = 0.05:0.05:0.5;
lSE = zeros(length(th),3,Monte);
gSE = zeros(length(th),3,Monte);

prm.nSatellites = 20;                                 % 卫星数量
% LEO用户端接收参数
prm.nLEOUser = 36;                                    % LEO用户数量
prm.nTxRFchains = 37;                                 % 设置卫星发射机射频链路数
prm.leoPt = prm.nLEOUser;                             % 每LEO卫星的发射功率上限
prm.leoPnVar = (10*pi/180)^2;                         % 相位噪声为2.55°
prm.leoPN = 10*pi/180;
prm.leosnr = 10;                                      % 信噪比 (SNR)
prm.siaTh = 0.04;                                     % 系统间干扰阈值
prm.HlgErrVar = 1e-4;                                 % LEO-GU 信道误差水平
prm.iterNumDiFP = 15;                                 % LEO分布式算法迭代次数

% GEO用户端接收参数
prm.nReflector = 7;
prm.nGroup = prm.nReflector;                          % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;          % GEO用户数量
% GEO卫星发射机参数
prm.xifit = 1;                                        % DVB-S2X速率拟合参数
prm.qosth = 4;                                        % QoS速率阈值
prm.geoPt = 2;                                        % 功率上限
prm.geosnr = 10;                                      % GEO系统信噪比
prm.geoPnVar = (15*pi/180)^2;                         % GEO波束成形算法设定相位噪声为 15°
prm.geoPN = 15*pi/180;                                % Hgg信道相位噪声为 15°
prm.iterNumNEPv = 15;                                 % 算法外层迭代次数

lgint = zeros(prm.nGEOUser,3,Monte);

prm = repmat(prm,length(th),1);
for i=1:length(th)
    prm(i).siaTh = th(i);
end


parfor i = 1:Monte    
    disp(i);
    chann = load("20LEO_36LU_GU_7_5/channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll;
    Hg = chann.Hgg;
    Hlg = chann.Hlg;                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    Hgl = chann.Hgl;

    % GEO波束成形
    Wg = NEPvLSE(prm(1),Hg);
    glint = vec(pagenorm(pagemtimes(repmat(Wg',[1,1,prm(1).nLEOUser]),permute(Hgl,[1,3,2]))).^2);  % 计算GEO系统对LEO系统的干扰

    % LEO波束成形
    lse = zeros(length(th),3);
    gse = zeros(length(th),3);
    for t = 1:length(th)
        % disp(t);
        Wl1 = DiFP_ADMM(prm(t),Hl,Hlg,'thEnlarge',1.5);
        Wl2 = CFP_ADMM(prm(t),Hl,Hlg);
        Wl3 = NCFP_ADMM(prm(t),Hl,Hlg);
        
        [lSE1,lRate1] = getLeoRate(Hl,Wl1,prm(t).leosnr,"interference",glint);
        [lSE2,lRate2] = getLeoRate(Hl,Wl2,prm(t).leosnr,"interference",glint);
        [lSE3,lRate3] = getLeoRate(Hl,Wl3,prm(t).leosnr,"interference",glint);

        lgint1 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl1),2,2).^2,3),[prm(t).nUserPerGroup,prm(t).nGroup]).';
        lgint2 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl2),2,2).^2,3),[prm(t).nUserPerGroup,prm(t).nGroup]).';
        lgint3 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl3),2,2).^2,3),[prm(t).nUserPerGroup,prm(t).nGroup]).';

        [gminSE1,gRate1,gSE1] = getGeoRate(prm(t),Hg,Wg,prm(t).geosnr,"interference",lgint1);
        [gminSE2,gRate2,gSE2] = getGeoRate(prm(t),Hg,Wg,prm(t).geosnr,"interference",lgint2);
        [gminSE3,gRate3,gSE3] = getGeoRate(prm(t),Hg,Wg,prm(t).geosnr,"interference",lgint3);

        gse(t,:) = [gSE1,gSE2,gSE3];
        
        lse(t,:) = [lSE1,lSE2,lSE3];
    end
    lSE(:,:,i) = lse;
    gSE(:,:,i) = gse;
    lgint(:,:,i) = [vec(lgint1) vec(lgint2) vec(lgint3)];
end
avelSE = sum(lSE,3)/Monte;
avegSE = sum(gSE,3)/Monte;
save Results/autosave/figureC_4_5.mat;
