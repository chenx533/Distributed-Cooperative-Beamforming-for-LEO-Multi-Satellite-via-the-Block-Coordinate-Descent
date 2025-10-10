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
function [Hll,Hlg] = SoundChanStateInfo(prm,ll_link,luChanMatrix,guChanMatrix)%(prm,link,chanMatrix)
    Nlu = prm.nLeoUser;
    Ngu = prm.nGeoGroup*prm.nUserGeoBeam;
    Ns = prm.nLEOSat;
    
    aod = zeros(1,Nlu);         % 记录用户方位角信息
    zod = zeros(1,Nlu);         % 记录用户俯仰角信息
    Hll = zeros(Nlu,Nlu,Ns);
    Hlg = zeros(Nlu,Ngu,Ns);
    for c = 1:Ns

        % 转换到相控阵视角
        for k = 1:Nlu
            [aod(k),zod(k)]=glb2loc(ll_link(c,k).AoA-180,-ll_link(c,k).EoA);
            if aod(k) > 180
                aod(k) = aod(k)-360;
            end
        end
    
        % 根据阵列生成特定的波束成形权值计算函数
        array = phased.URA('Size',[sqrt(prm.leoNtx) ...
            sqrt(prm.leoNtx)],'ElementSpacing',prm.lambda/2);
        steervec = phased.SteeringVector('SensorArray',array);  
        % 生成波束控制参数
        beamWeight = steervec(prm.carrierFrequency,[aod;zod]);  
    
        Hll(:,:,c) = beamWeight'*luChanMatrix(:,:,c);        % 计算降维后的LEO用户CSI
        Hll(:,:,c) = Hll(:,:,c)./vecnorm(Hll(:,:,c));      % 归一化信道

        Hlg(:,:,c) = beamWeight'*guChanMatrix(:,:,c);        % 计算降维后的LEO用户CSI
        Hlg(:,:,c) = Hlg(:,:,c)./vecnorm(Hlg(:,:,c));      % 归一化信道
    end
end

