%% generateNTNChannel.m
% 用途：根据环境，传播条件，频段，俯仰角等自定义NTN CDL信道

% 输入：prm —— 系统参数及卫星参数，形式为结构体
%      user —— 用户参数，结构体数组，保存各用户的俯仰角等参数


% 输出：ntnchan —— nrCDL对象
%      ChanResponse —— 通过信道估计得到的信道响应，不含多普勒频偏
%      pathGainsOut —— 真实信道增益，包含多普勒频偏影响
%      sampleTimes —— 采样时刻，单位为s

% 执行示例：
% [ntnChan,chanResponse,pathGainsOut,sampleTimes] = GenerateNTNChannel(prm,user);

% 备注：在main函数中定义参数后，调用本函数即可生成信道。

% 最后修改日期：xxx
% =========================================================================
function [ntnChan,chanResponse,pathGainsOut,sampleTimes] = generateNTNChannel(prm,user)
    
    %加载参数表格，见3GPP TR 38.811 table 6.7.2
    load(user.environment+"_"+user.propagation+"_"+"Ka.mat");   % 根据环境，传播条件及频段，确定选用的表格参数
    load("t672_1aa.mat");
    load("t672_1ab.mat");
    
    elang = user.elevation;                                     % 仰角变量多处使用，对变量名进行简化
    angind = round(elang/10);                                   % 仰角对应的表格列下标
    % 创建传统配置的CDL信道，示例配置场景为NLOS，Ka波段，Suburban场景，查阅Table 6.7.2-6b
    ntnChan = nrCDLChannel('DelayProfile','Custom');            %CDL信道采用自定义配置文件
    N=configfile('N',angind).Variables;                         % 查表获得相应场景和仰角下的簇数目
    
    hasLOSPath=strcmp(user.propagation,'LOS');
    if hasLOSPath
        ntnChan.HasLOSCluster=true;
        K = configfile('σK',angind).Variables*randn+configfile('μK',angind).Variables;
        %生成大尺度系数DS和时延
        DS = 10^(configfile('σDS',angind).Variables*randn+configfile('μDS',angind).Variables);
        rtau = configfile('rτ',angind).Variables;
        delay = sort(-rtau*DS*log(rand(1,N)));
        delay = delay-min(delay);
        Ctau=0.7705-0.0433*K+0.0002*K^2+0.000017*K^3;
        ntnChan.PathDelays = delay/Ctau;
        %生成平均功率增益
        Pn = exp(-delay*(rtau-1)/(rtau*DS))*10^(-configfile('ζ',angind).Variables*randn/10);
        KR = db2pow(K);
        Pn = (1/(KR+1))*Pn/sum(Pn);
        Pn(1) = Pn(1)+KR/(KR+1);
        ntnChan.KFactorFirstCluster=Pn(1)-Pn(2);
        ntnChan.AveragePathGains = 20*log10(Pn)-max(20*log10(Pn));
        %生成AoA角度
        Cphi = t672_1aa(num2str(N),:).Variables;
        Cphi = Cphi*(1.1035-0.028*K-0.002*K^2+0.0001*K^3);
        ASA = 10^(configfile('σASA',angind).Variables*randn+configfile('μASA',angind).Variables);
        AOA = 2*(ASA/1.4)*sqrt(-log(Pn/max(Pn)))/Cphi;
        AOA = (2*rand(1,N)-1).*AOA + ASA*randn(1,N)/7;
        AOA = AOA - AOA(1) + user.azimuth;
        AOA = mod(AOA,360);
        ntnChan.AnglesAoA =AOA;
        %生成AoD角度
        ASD = 10^(configfile('σASD',angind).Variables*randn+configfile('μASD',angind).Variables);
        AOD = 2*(ASD/1.4)*sqrt(-log(Pn/max(Pn)))/Cphi;
        AOD = (2*rand(1,N)-1).*AOD + ASD*randn(1,N)/7;
        AOD = AOD - AOD(1) + mod(user.azimuth-180,360);
        ntnChan.AnglesAoD = AOD;
        %生成ZoA角度
        Ctheta = t672_1ab(num2str(N),:).Variables;
        Ctheta = Ctheta*(1.3086+0.0339*K-0.0077*K^2+0.0002*K^3);
        ZSA = 10^(configfile('σZSA',angind).Variables*randn+configfile('μZSA',angind).Variables);
        ZOA = -ZSA*log(Pn/max(Pn))/Ctheta;
        ZOA = (2*rand(1,N)-1).*ZOA + ZSA*randn(1,N)/7;
        ZOA = ZOA -ZOA(1) + 90 - elang;
        ZOA = mod(ZOA,180);
        ntnChan.AnglesZoA = ZOA;
        %生成ZoD角度
        ZSD = 10^(configfile('σZSD',angind).Variables*randn+configfile('μZSD',angind).Variables);
        ZOD = -ZSD*log(Pn/max(Pn))/Ctheta;
        ZOD = (2*rand(1,N)-1).*ZOD + ZSD*randn(1,N)/7;
        ZOD = ZOD - ZOD(1) + 90 + elang;
        ntnChan.AnglesZoD = ZOD;
        %生成簇角度扩展
        ntnChan.AngleSpreads = [configfile('cASD',angind).Variables configfile('cASA',angind).Variables 0 configfile('cZSA',angind).Variables];     %查表获取簇角度扩展
    else
        %生成大尺度系数DS和时延
        DS = 10^(configfile('σDS',angind).Variables*randn+configfile('μDS',angind).Variables);
        rtau = configfile('rτ',angind).Variables;
        delay = sort(-rtau*DS*log(rand(1,N)));
        delay = delay-min(delay);
        ntnChan.PathDelays = delay;
        %生成平均功率增益
        Pn = exp(-delay*(rtau-1)/(rtau*DS))*10^(-configfile('ζ',angind).Variables*randn/10);
        Pn = Pn/sum(Pn);
        ntnChan.AveragePathGains = 20*log10(Pn)-max(20*log10(Pn));
        %生成AoA角度
        ASA = 10^(configfile('σASA',angind).Variables*randn+configfile('μASA',angind).Variables);
        AOA = 2*(ASA/1.4)*sqrt(-log(Pn/max(Pn)))/t672_1aa(num2str(N),:).Variables;
        AOA = (2*rand(1,N)-1).*AOA + ASA*randn(1,N)/7+user.azimuth;
        AOA = mod(AOA,360);
        ntnChan.AnglesAoA =AOA;
        %生成AoD角度
        ASD = 10^(configfile('σASD',angind).Variables*randn+configfile('μASD',angind).Variables);
        AOD = 2*(ASD/1.4)*sqrt(-log(Pn/max(Pn)))/t672_1aa(num2str(N),:).Variables;
        AOD = (2*rand(1,N)-1).*AOD + ASD*randn(1,N)/7+mod(user.azimuth-180,360);
        ntnChan.AnglesAoD = AOD;
        %生成ZoA角度
        ZSA = 10^(configfile('σZSA',angind).Variables*randn+configfile('μZSA',angind).Variables);
        ZOA = -ZSA*log(Pn/max(Pn))/t672_1ab(num2str(N),:).Variables;
        ZOA = (2*rand(1,N)-1).*ZOA + ZSA*randn(1,N)/7 + 90 - elang;
        ZOA = mod(ZOA,180);
        ntnChan.AnglesZoA = ZOA;
        %生成ZoD角度
        ZSD = 10^(configfile('σZSD',angind).Variables*randn+configfile('μZSD',angind).Variables);
        ZOD = -ZSD*log(Pn/max(Pn))/t672_1ab(num2str(N),:).Variables;
        ZOD = (2*rand(1,N)-1).*ZOD + ZSD*randn(1,N)/7 + 90 + elang;
        ntnChan.AnglesZoD = ZOD;
        %生成簇角度扩展
        ntnChan.AngleSpreads = [configfile('cASD',angind).Variables configfile('cASA',angind).Variables 0 configfile('cZSA',angind).Variables];     %查表获取簇角度扩展
    end
    ntnChan.CarrierFrequency = prm.carrierFrequency;                % 载波频率
    ntnChan.MaximumDopplerShift = user.dopplerOffset;               % 最大多普勒频移设置为卫星多普勒频偏
    ntnChan.SampleRate = prm.sampleRate;                            % 采样率，窄带通常为7.68MHz(采样率的设置见HelperSetupNTNChannel.m: 'default 30.72e6 for TDL, 7.68e6 for narrowband')
    ntnChan.TransmitAntennaArray.Size = [sqrt(prm.nTxAntennas) sqrt(prm.nTxAntennas) 1 1 1];              %8×8发射天线，单极化，面板行数和列数都为1  
    ntnChan.TransmitArrayOrientation = [0;90;0];                    % 下倾角转过90°，即面板水平放置
    ntnChan.ReceiveAntennaArray.Size = [sqrt(prm.nRxAntennas) sqrt(prm.nRxAntennas) 1 1 1];     %4×4接收天线，单极化，面板行数和列数都为1 
    ntnChan.ReceiveArrayOrientation = [0;90;0];                     % 下倾角转过90°，即面板水平放置
    ntnChan.SampleDensity = Inf;                                    % 信道采样率最高，每个样本一个信道采样点
    ntnChan.ChannelFiltering = false;                               % 设置为false，便于输出增益和采样时间，并叠加多普勒
    ntnChan.NumTimeSamples = prm.nTimeSamples;                      % 设置时间样本数
    [chanResponse,sampleTimes] = ntnChan();                         % 输出增益和采样时间
    %模拟信道多普勒频偏
    chanResponse = sum(chanResponse,2);
    pathGainsOut = chanResponse.*exp(1i*2*pi*user.dopplerOffset*sampleTimes);    %叠加多普勒频偏

end  