function [lat,lon,beamAzEl] = getGTPos(geoSatPos,R,nUserPerGeoBeam)
% geoSatPos为GEO卫星星下点坐标
% R为GEO卫星覆盖半径
% nUserPerGeoBeam为每个GEO波束（用户组）中的用户数量
l = R/sqrt(7);
beamctr_lat = geoSatPos(1)+[0;sqrt(3)*l;sqrt(3)*l/2;-sqrt(3)*l/2;-sqrt(3)*l;-sqrt(3)*l/2;sqrt(3)*l/2];
beamctr_lon = geoSatPos(2)+[0;0;1.5*l;1.5*l;0;-1.5*l;-1.5*l];
lat = repelem(beamctr_lat,nUserPerGeoBeam) -1.5 + 3*rand(7*5,1);  % 用户纬度围绕中心坐标按[-1 1]的范围均匀分布
lon = repelem(beamctr_lon,nUserPerGeoBeam) -1.5 + 3*rand(7*5,1);  % 用户经度围绕中心坐标按[-1 1]的范围均匀分布

geo_lat = geoSatPos(1);
geo_lon = geoSatPos(2);
geo_h0 = geoSatPos(3);

[az,el,~] = geodetic2aer(beamctr_lat,beamctr_lon,0,geo_lat,geo_lon,geo_h0,wgs84Ellipsoid);
beamAzEl = [az el].';

end