function d = satudist(el,H)
% 根据卫星高度和地面用户的仰角，计算卫星和用户的距离，以km为单位
theta=el+90;
R=physconst('EarthRadius');
d=2*R*cosd(theta)+sqrt((2*R*cosd(theta))^2-4*(R^2-(R+H)^2));
d=d/1000;
end

