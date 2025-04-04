function W = parallelBCD(prm,h)
    % 参数提取和预处理
    Nsat = prm.nSatellites;
    Nt = prm.nTxRFchains;
    Nu = prm.nLEOUser;
    sigma2 = (db2pow(prm.snr))^(-1);    % 噪声
    Pmax = 1*Nu;
    hres = reshape(h,[Nt,1,Nu,Nsat]);
    H = pagemtimes(hres,pagectranspose(hres));
    I = sparse(eye(Nu));

    % -------------------初始化变量W0和全局变量gamma, Y----------------------
    W = rand(Nt,Nu)+1i*rand(Nt,Nu);
    W = repmat(W/norm(W,"fro"),[1,1,Nsat]);
    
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
    %----------------------------------------------------------------------

    % FP迭代更新
    R0 = -0.1;
    while (R-R0) > 0.5
        R0 = R

        % 分布式更新局部变量
        parfor c = 1:Nsat
            hc = h(:,:,c);
            Hc = H(:,:,:,c);
            yc = Y(c,:).';
            alpha = vec(sqrt(1+gamma).*yc'.*hc);
            Omega = kron(I,sum(reshape(vecnorm(Y).^2,[1,1,Nu]).*Hc,3));
            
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

            % 局部节点上传压缩信息varphi
            HW(:,:,c) = h(:,:,c)'*W(:,:,c);
            varphi(c,:) = diag(HW(:,:,c));
        end

        % 局部节点上传压缩信息psi
        psi = reshape(sum(abs(HW).^2,2),[Nu,Nsat]).';
        
        % 更新全局变量
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
        R = sum(log2(1+gamma));
    end
end

function x = Lagrange(A,b,t)
    p = 0;
    q = 0.3;
    c = (p + q)/2;
    interval = q - p;
    I = sparse(eye(size(A)));
    while (interval > 3e-2)
        x = (A + c*I)\b;
        if norm(x)^2 > t
            p = c;
        else
            q = c;
        end
        c = (p + q)/2;
        interval = q - p;
    end
end