function [lat,lon] = getLUPos(geoSatPos,R,nLeoUser)
% geoSatPos为GEO卫星星下点坐标
% R为GEO卫星覆盖半径
% nLeoUser为LEO用户数量
theta = sort(2*pi*rand(1,nLeoUser)); % 均匀分布的角度
r = R .* sqrt(rand(1,nLeoUser)); % 均匀分布的半径

% 转换为笛卡尔坐标
lat = geoSatPos(1) + r .* sin(theta);
lon = geoSatPos(2) + r .* cos(theta);

end