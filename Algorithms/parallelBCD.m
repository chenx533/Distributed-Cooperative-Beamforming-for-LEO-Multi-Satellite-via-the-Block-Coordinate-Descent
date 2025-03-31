function W = parallelBCD(prm,h)
    Nsat = prm.nSatellites;
    Nt = prm.nTxRFchains;
    Nu = prm.nUser;
    sigma2 = (db2pow(prm.snr))^(-1);    % 噪声
    Pmax = 1*Nu;
    hres = reshape(h,[Nt,1,Nu,Nsat]);
    H = pagemtimes(hres,pagectranspose(hres));

    % 初始化变量W0和全局变量gamma, Y
    W = zeros(Nt,Nu,Nsat);
    for c = 1:Nsat
        W(:,:,c) = init(prm,h(:,:,c));
    end
    
    % 局部节点上传压缩信息
    HW = pagemtimes(pagectranspose(h),W);
    varphi = zeros(Nsat,Nu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));
    end
    psi = reshape(sum(abs(HW).^2,2),[Nu,Nsat]).';
    
    % 全局变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
    R = sum(log2(1+gamma));

    % 
    t = 0;
    R0 = -0.1;
    while (R-R0) > 0.5
        R0 = R;

        % 更新局部变量
        for c = 1:Nsat
            hc = h(:,:,c);
            Hc = H(:,:,:,c);
            yc = Y(c,:).';
            alpha = vec(sqrt(1+gamma).*yc'.*hc);
            Omega = kron(eye(Nu),sum(reshape(vecnorm(Y).^2,[1,1,Nu]).*Hc,3));
            
            % if sum(sum(imag(Omega))) < 1e-12
            %     Omega = real(Omega);
            % end
            % cvx_begin quiet
            %     variable wc(Nt*Nu,1) complex
            %     minimize real(wc'*Omega*wc)-2*real(alpha'*wc)%quad_form(wc,Omega)
            %     subject to
            %         sum_square_abs(wc) <= Pmax;
            % cvx_end

            wc = Lagrange(Omega,alpha,Pmax);
            W(:,:,c) = reshape(wc,[Nt,Nu]);

            HW(:,:,c) = h(:,:,c)'*W(:,:,c);
            varphi(c,:) = diag(HW(:,:,c));
        end

        % 局部节点上传压缩信息
        % HW = pagemtimes(pagectranspose(h),W);
        % for c = 1:Nsat
        %     varphi(c,:) = diag(HW(:,:,c));
        % end
        psi = reshape(sum(abs(HW).^2,2),[Nu,Nsat]).';
        
        % 更新全局变量
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
        R = sum(log2(1+gamma));

    end
end

function weight = init(prm,h)
    % 初始化变量
    Nt = prm.nTxRFchains; % 总天线数=RF链路数×卫星数
    Nu = prm.nUser;
    % w = zeros(Nt,Nu);              % 初始化波束成形矩阵
    % 
    % H = h*h';
    % for k = 1:Nu
    %     w(:,k) = (H + 1/db2pow(prm.snr)*eye(Nt))\h(:,k);
    % end
    
    w = rand(Nt,Nu)+1i*rand(Nt,Nu);
    
    p = sqrt(Nu/trace(w'*w));
    weight = p*w;

end

function x = Lagrange(A,b,t)
    A = sparse(A);
    p = 0;
    q = 2;
    c = (p + q)/2;
    interval = q - p;
    I = sparse(eye(size(A)));
    while (interval > 1e-2)
        x = (A'+c*I)\b;
        if norm(x)^2 > t
            p = c;
        else
            q = c;
        end
        c = (p + q)/2;
        interval = q - p;
    end
end