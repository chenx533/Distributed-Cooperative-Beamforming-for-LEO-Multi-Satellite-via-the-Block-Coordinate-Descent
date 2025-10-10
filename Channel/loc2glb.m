function [gaz,gel] = loc2glb(laz,lel)
% 将局部坐标系下的俯仰角转化为全局坐标系下的俯仰角
lx=cosd(lel)*cosd(laz);
ly=cosd(lel)*sind(laz);
lz=sind(lel);
gx=lz;
gy=ly;
gz=-lx;
gaz=mod(rad2deg(atan(gy/gx))+180*(gx<0),360);
gel=rad2deg(atan(gz/sqrt(gx^2+gy^2)));
end