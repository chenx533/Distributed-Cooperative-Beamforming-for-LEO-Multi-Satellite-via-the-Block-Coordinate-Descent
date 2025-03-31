%% SoundChanStateInfo.m
% 用途：通过模拟预波束，得到降维后的波束域CSI

% 输入：prm —— 系统参数及卫星参数，形式为结构体
%      link —— 链路参数，结构体数组，保存各链路的俯仰角等参数
%      chanMatrix —— 原始的全维度信道状态信息

% 输出：csi —— 降维后的CSI

% 执行示例：
% csi = SoundChanStateInfo(prm,link,chanMatrix);  

% 最后修改日期：2024年3月3日
% =========================================================================
function csi = SoundChanStateInfo(prm,link,chanMatrix)
    aod = zeros(1,prm.nUser);         % 记录用户方位角信息
    zod = zeros(1,prm.nUser);         % 记录用户俯仰角信息
    csi = zeros(prm.nTxRFchains,prm.nUser,prm.nSatellites);
    for c = 1:prm.nSatellites

        % 转换到相控阵视角
        for k = 1:prm.nUser
            [aod(k),zod(k)]=glb2loc(link{k,c}.azimuth-180,-link{k,c}.elevation);
            if aod(k) > 180
                aod(k) = aod(k)-360;
            end
        end
    
        % 根据阵列生成特定的波束成形权值计算函数
        array = phased.URA('Size',[sqrt(prm.nTxAntennas) ...
            sqrt(prm.nTxAntennas)],'ElementSpacing',prm.lambda/2);
        steervec = phased.SteeringVector('SensorArray',array);  
        % 生成波束控制参数
        beamWeight = steervec(prm.carrierFrequency,[aod;zod]);  
    
        csi(:,:,c) = beamWeight'*chanMatrix(:,:,c);        % 计算降维后的CSI
        csi(:,:,c) = csi(:,:,c)./vecnorm(csi(:,:,c));      % 归一化信道
    end
end

