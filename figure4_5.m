clear all;
clc;

Monte = 256;
th = 0.01:0.02:0.15;%th = 0.05:0.05:0.5;
lSE = zeros(length(th),3,Monte);
gSE = zeros(length(th),3,Monte);
% LEO星地信道参数
prm.sigmaPhaseNoise2 = (10*pi/180)^2;                   % 相位噪声为2.55°
prm.nSatellites = 4;                                    % 卫星数量
% LEO用户端接收参数
prm.nRxAntennas = 1;                                  % 用户天线数量
prm.nLEOUser = 36;                                    % LEO用户数量
prm.snr = 10;                                         % 信噪比 (SNR)
% GEO用户端接收参数
prm.nGroup = 7;                                       % GEO多播组数量
prm.nUserPerGroup = 5;                                % 每GEO多播组用户数量
prm.nGEOUser = prm.nGroup*prm.nUserPerGroup;                                    % GEO用户数量
% LEO卫星发射机参数
prm.nTxRFchains = prm.nLEOUser;                       % 设置卫星发射机射频链路数，与用户数相同
prm.nTxAntennas = 1024;                               % 设置卫星发射天线数，默认为1024
% GEO卫星发射机参数
prm.nReflector = 7;
prm.xifit = 1.473;
prm.iternum = 15;
prm.siath = 0.04;                                     %系统间干扰阈值
prm = repmat(prm,length(th),1);
for i=1:length(th)
    prm(i).siath = th(i);
end

parfor i = 1:Monte    
    disp(i);
    chann = load("channMatrix_Monte_"+num2str(i)+".mat");
    Hl = chann.Hll(:,:,1:4);
    Hg = chann.Hgg;
    Hlg = chann.Hlg(:,:,1:4);                                % 设置GEO用户数量并获取信道切片，注意上面的prm.nGEOUser要跟着修改
    Hgl = chann.Hgl;

    % GEO波束成形
    Wg = NEPvLSE(prm(1),Hg,'LDD');
    glint = vec(pagenorm(pagemtimes(repmat(Wg',[1,1,prm(1).nLEOUser]),permute(Hgl,[1,3,2]))).^2);  % 计算GEO系统对LEO系统的干扰

    % LEO波束成形
    lse = zeros(length(th),3);
    gse = zeros(length(th),3);
    for t = 1:length(th)
        Wl1 = DiFP_ADMM(prm(t),Hl,Hlg);
        Wl2 = CFP_ADMM(prm(t),Hl,Hlg);
        Wl3 = NCFP_ADMM(prm(t),Hl,Hlg);
        
        [lRate1,lSE1] = getLeoRate(prm(t),Hl,Wl1,glint,prm(t).snr);
        [lRate2,lSE2] = getLeoRate(prm(t),Hl,Wl2,glint,prm(t).snr);
        [lRate3,lSE3] = getLeoRate(prm(t),Hl,Wl3,glint,prm(t).snr);

        lgint1 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl1),2,2).^2,3),[prm(t).nUserPerGroup,prm(t).nGroup]).';
        lgint2 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl2),2,2).^2,3),[prm(t).nUserPerGroup,prm(t).nGroup]).';
        lgint3 = reshape(sum(vecnorm(pagemtimes(pagectranspose(Hlg),Wl3),2,2).^2,3),[prm(t).nUserPerGroup,prm(t).nGroup]).';

        [gminSE1,gRate1,gSE1] = getGeoRate(prm(t),Hg,Wg,lgint1,prm(t).snr);
        [gminSE2,gRate2,gSE2] = getGeoRate(prm(t),Hg,Wg,lgint2,prm(t).snr);
        [gminSE3,gRate3,gSE3] = getGeoRate(prm(t),Hg,Wg,lgint3,prm(t).snr);

        gse(t,:) = [gSE1,gSE2,gSE3];
        
        lse(t,:) = [lSE1,lSE2,lSE3];
    end
    lSE(:,:,i) = lse;
    gSE(:,:,i) = gse;
end
lSE = sum(lSE,3)/Monte;
gSE = sum(gSE,3)/Monte;
