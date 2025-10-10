%% getHetSysCSI.m
% 用途：获取异构的GEO-LEO系统CSI

% 输入：prm —— 系统参数及卫星参数，形式为结构体

% 输出：Hgg —— GEO-GT 信道，维度为[GEO天线(波束)数×用户数×用户组数]
%       Hgl —— GEO-LU 信道，维度为[GEO天线(波束)数×用户数×1]
%       Hll —— LEO-LU 信道，维度为[LEO卫星RF链路数×用户数×卫星数]
%       Hlg —— LEO-GT 信道，维度为[LEO卫星RF链路数×用户数×卫星数]

% 执行示例：
% [Hgg,Hgl,Hll,Hlg] = getHetSysCSI(prm);

% 备注：在main函数中定义参数后，调用本函数即可生成信道。

% 最后修改日期：2025-01-14
% =========================================================================
function [Hgg,Hgl,Hll,Hlg] = getHetSysCSI(prm)
    % 初始化星地链路对象
    gg_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nGeoGroup,prm.nUserGeoBeam);
    gl_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),1,prm.nLeoUser);
    ll_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nLEOSat,prm.nLeoUser);
    lg_link = repmat(struct('AoA',0,'EoA',0,'AoD',0,'EoD',0),prm.nLEOSat,prm.nGeoGroup*prm.nUserGeoBeam);

    % 获取GEO-GT链路的四个角度
    [AoA,EoA] = aer(prm.geoTml,prm.geoSat,prm.time);
    [AoD,EoD] = aer(prm.geoSat,prm.geoTml,prm.time);
    gg_link = reshape(table2struct(table(AoA,EoA,AoD,EoD)),[prm.nUserGeoBeam,prm.nGeoGroup]).';

    % 获取GEO-LU链路的四个角度
    [AoA,EoA] = aer(prm.leoUser,prm.geoSat,prm.time);
    [AoD,EoD] = aer(prm.geoSat,prm.leoUser,prm.time);
    gl_link = table2struct(table(AoA,EoA,AoD,EoD)).';

    % 获取LEO-LU链路的四个角度
    for u = 1:prm.nLeoUser
        [AoA,EoA] = aer(prm.leoUser(u),prm.leoSat,prm.time);
        [AoD,EoD] = aer(prm.leoSat,prm.leoUser(u),prm.time);
        ll_link(:,u) = table2struct(table(AoA,EoA,AoD,EoD));
    end

    % 获取LEO-GT链路的四个角度
    for i = 1:prm.nGeoGroup*prm.nUserGeoBeam
        [AoA,EoA] = aer(prm.geoTml(i),prm.leoSat,prm.time);
        [AoD,EoD] = aer(prm.leoSat,prm.geoTml(i),prm.time);
        lg_link(:,i) = table2struct(table(AoA,EoA,AoD,EoD));
    end

    % 获取四个CSI矩阵
    Hgg = generateMultiBeamChannel(prm,gg_link);
    Hgl = generateMultiBeamChannel(prm,gl_link);
    Hgl = prm.polarloss*Hgl;
    [Hll,Hlg] = generatePhaseArrayChannel(prm,ll_link,lg_link);
end


function [Hll,Hlg] = generatePhaseArrayChannel(prm,ll_link,lg_link)
    Nt = prm.leoNtx;
    Nlu = prm.nLeoUser;
    Ngu = prm.nGeoGroup*prm.nUserGeoBeam;
    Ns = prm.nLEOSat;

    for c = 1:Ns
        for u = 1:Nlu
            ll_link(c,u).environment = 'Suburban';         % 设置传播环境
            ll_link(c,u).propagation = 'LOS';              % 设置传播条件

            % 生成链路信道响应
            chanResponse = generateNTNChannel(prm,ll_link(c,u));
            ll_link(c,u).chanResponse = chanResponse;
        end
    end

    for c = 1:Ns
        for u = 1:Ngu
            lg_link(c,u).environment = 'Suburban';         % 设置传播环境
            lg_link(c,u).propagation = 'LOS';              % 设置传播条件

            % 生成链路信道响应
            chanResponse = generateNTNChannel(prm,lg_link(c,u));
            lg_link(c,u).chanResponse = chanResponse;
        end
    end

    luChanMatrix = PerfectChannelEstimate(Nt,Nlu,Ns,ll_link);
    guChanMatrix = PerfectChannelEstimate(Nt,Ngu,Ns,lg_link);
    [Hll,Hlg] = SoundChanStateInfo(prm,ll_link,luChanMatrix,guChanMatrix);
    Hlg = prm.polarloss*Hlg;
end

