function varPhi = getOffAxisAngle(groupAzEl,userAzEl)
    [~,nBeam] = size(groupAzEl);
    [~,nUser,nGroup] = size(userAzEl);
    % PhiTheta为两行矩阵，第一行代表俯仰角，第二行代表方位角，第i列代表用户i
    varPhi = zeros(nBeam,nUser,nGroup);
    for i = 1:nGroup
        for n = 1:nUser
            temp = repmat(userAzEl(:,n,i),1,nBeam);
            varPhi(:,n,i) = calculateTheta(groupAzEl,temp);
        end
    end
end

function theta = calculateTheta(PhiTheta1,PhiTheta2)
    theta = acosd(sind(PhiTheta1(2,:)).*sind(PhiTheta2(2,:))+cosd(PhiTheta1(2,:)).*cosd(PhiTheta2(2,:)).*cosd(PhiTheta1(1,:)-PhiTheta2(1,:)));
end