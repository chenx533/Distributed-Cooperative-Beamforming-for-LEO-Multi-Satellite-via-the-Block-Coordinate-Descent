clear all;
clc;

% -----------------------------添加文件夹路径------------------------------
fullpath = mfilename("fullpath");
[path,name] = fileparts(fullpath);
addpath(genpath(path));

nowTime = datetime('now');
folderName = "Channel_Data_" + datestr(nowTime, 'yyyymmddHHMM');
mkdir(folderName);

t=0;
while(1)   
    % --------------------------------场景参数---------------------------------
    prm.earthRadius = physconst('EarthRadius');                                 % 地球半径
    prm.lightSpeed = physconst('LightSpeed');                                   % 光速
    prm.boltzmann = physconst('Boltzmann');                                     % 玻尔兹曼常数为1.38×10^-23 J/K
                                
    prm.startTime = datetime(2024,1,9,20,35,0);                                 % 起始时间为2024年1月9日12:00:00 UTC
    prm.stopTime = datetime(2024,1,9,20,45,0);                                  % 结束时间为2024年1月10日13:00:00 UTC
    prm.time = datetime(2024,1,9,20,39,08);                                     % 观测时间为2024年1月9日14:25:16 UTC，卫星119,297,299,817,915
    prm.geoSatHeight = 3.5786e7;                                                % GEO卫星轨道高度
    prm.nGeoGroup = 7;                                                          % GEO用户组数量为7，不可修改
    prm.nUserGeoBeam = 5;                                                       % GEO波束中的用户数量
    prm.leoSatSpeed = 7562.2;                                                   % LEO卫星速度
    prm.leoSatHeight = 500000;                                                  % LEO卫星高度为600km
    prm.nLEOSat = 5;                                                            % LEO卫星数量
    prm.nLeoUser = 36;                                                          % LEO用户数量
    
    % --------------------------------生成场景---------------------------------
    prm.sc = satelliteScenario(prm.startTime,prm.stopTime,30);                  % 新建卫星场景，采样间隔30s    
    % 生成GEO卫星
    prm.geoSat = satellite(prm.sc,'geoSatellite.tle');                          % 通过TLE文件添加GEO卫星
    prm.geoSatPos = states(prm.geoSat,prm.time,CoordinateFrame='geographic');   % 获取GEO卫星坐标    
    % 生成GEO终端
    [lat,lon,beamAzEl] = getGTPos(prm.geoSatPos,12.4342,prm.nUserGeoBeam);      % 根据GEO卫星坐标确定终端分布的坐标
    prm.groupAngle = beamAzEl;                                                  % 确定GEO星-地波束俯仰角
    prm.geoTml = groundStation(prm.sc,lat,lon);                                 % 添加GEO终端     
    % 生成LEO卫星
    prm.leoSat = satellite(prm.sc,'leoSatellites.tle');                         % 通过TLE文件添加LEO卫星
    prm.leoSatPos = states(prm.leoSat,prm.time,CoordinateFrame='geographic');   % 确定每颗LEO卫星的坐标
    prm.leoSysCtrPos = mean(prm.leoSatPos,3);                                   % 确定LEO星座中心的坐标
    % 生成LEO用户
    [lat,lon] = getLUPos(prm.leoSysCtrPos,10,prm.nLeoUser);                     % 根据LEO星座中心坐标确定LU用户坐标
    prm.leoUser = groundStation(prm.sc,lat,lon);                                % 添加LEO用户
    
    % ----------------------------信道与收发机参数-----------------------------
    prm.chanType = 'Narrowband';                                                % 信道类型为窄带
    prm.carrierFrequency = 2e9;                                                % 信道载波为20GHz
    prm.bandWidth = 20e6;                                                        % 信道带宽为5MHz
    prm.lambda = prm.lightSpeed/prm.carrierFrequency;                           % 计算波长
    prm.phaseNoiseVar = 10*pi/180;                                              % 信道相位噪声偏差为10°
    prm.rainFadingMean = -2.6;                                                  % 雨衰服从对数分布，均值为-2.6dB
    prm.rainFadingVar = 1.63;                                                   % 雨衰服对数分布方差为1.63dB
    % 设置GEO卫星发射机
    prm.geoNtx = prm.nGeoGroup;                                                 % 设置GEO卫星发射天线数与波束数相同
    prm.geoTxGain = 58;                                                         % 发射天线增益（dBi）
    prm.geoAngle3db = 0.4011;                                                   % GEO卫星发射天线的3dB波束角
    prm.geoSnr = 10;                                                            % GEO信噪比
    % 设置LEO卫星发射机
    prm.leoNtx = 1024;                                                          % LEO卫星发射机天线数
    prm.leoNrfChains = 36;                                                      % LEO卫星发射机RF链路数
    % 设置GEO终端接收机
    prm.geoN0 = 1;                                                              % 接收机归一化噪声系数
    prm.geoRxGT = 19;                                                           % 接收机的G/T值（dB/K）
    % 设置LEO用户接收机
    prm.leoNrx = 1;                                                             % LEO用户天线数量
    prm.leoSnr = 10;                                                            % LEO信噪比 (SNR)
    prm.polarloss = 0.5;                                                        % GEO采用圆极化的反射面天线，LEO采用线极化的相控阵天线，极化损失为3dB
    
    % -------------------------------信道生成----------------------------------
    % 根据前面的参数生成异构的GEO-LEO卫星信道
    try
        [Hgg,Hgl,Hll,Hlg] = getHetSysCSI(prm);
    catch
        continue
    end
    t = t + 1;
    disp(t);
    filename = folderName + "/channMatrix_Monte_"+ num2str(t)+".mat";
    save(filename,"Hgg","Hgl","Hll","Hlg");
    if t == 1
        break
    end
end
