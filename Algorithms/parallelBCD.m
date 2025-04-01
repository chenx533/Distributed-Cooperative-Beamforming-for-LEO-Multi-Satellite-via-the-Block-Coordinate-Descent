function W = parallelBCD(prm,hl,hg)
    Nsat = prm.nSatellites;
    Nt = prm.nTxRFchains;
    Nlu = prm.nLEOUser;
    Ngu = prm.nGEOUser;
    sigma2 = (db2pow(prm.snr))^(-1);    % 噪声
    Pmax = 1*Nlu;
    hres = reshape(hl,[Nt,1,Nlu,Nsat]);
    Hl = pagemtimes(hres,pagectranspose(hres));
    hres = reshape(hg,[Nt,1,Ngu,Nsat]);
    Hg = pagemtimes(hres,pagectranspose(hres));
    Xi = zeros(Nlu*Nt,Nlu*Nt,Ngu,Nsat);
    tic
    for i = 1:Nsat
        for j = 1:Ngu
            Xi(:,:,j,i) = kron(eye(Nlu),Hg(:,:,j,i)+eps*eye(Nt));
        end
    end
    toc
    

    % 初始化变量W0和全局变量gamma, Y
    W = zeros(Nt,Nlu,Nsat);
    for c = 1:Nsat
        W(:,:,c) = init(prm);
    end
    
    % 局部节点上传压缩信息
    HW = pagemtimes(pagectranspose(hl),W);
    varphi = zeros(Nsat,Nlu);
    for c = 1:Nsat
        varphi(c,:) = diag(HW(:,:,c));
    end
    psi = reshape(sum(abs(HW).^2,2),[Nlu,Nsat]).';
    
    % 全局变量计算
    gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
    Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
    R = sum(log2(1+gamma));

    % 
    t = 0;
    R0 = -0.1;
    while (R-R0) > 0.01
        R0 = R

        % 更新局部变量
        for c = 1:Nsat
            hc = hl(:,:,c);
            Hc = Hl(:,:,:,c);
            yc = Y(c,:).';
            alpha = vec(sqrt(1+gamma).*yc'.*hc);
            Omega = kron(eye(Nlu),sum(reshape(vecnorm(Y).^2,[1,1,Nlu]).*Hc,3));
            
            if sum(sum(imag(Omega))) < 1e-12
                Omega = real(Omega);
            end
            Xi = real(Xi);
            cvx_begin
                variable wc(Nt*Nlu,1) complex
                minimize real(wc'*Omega*wc)-2*real(alpha'*wc)%quad_form(wc,Omega)
                subject to
                    for i=1:Ngu
                        quad_form(wc,Xi(:,:,i,c)) <= 0.05;
                    end
                    sum_square_abs(wc) <= Pmax;
            cvx_end

            % wc = QCQP1(Omega,alpha,Pmax);
            % wc = ADMM(Omega,alpha,Hg(:,:,:,c),[0.01*ones(Ngu,1);Pmax]);
            W(:,:,c) = reshape(wc,[Nt,Nlu]);

            HW(:,:,c) = hl(:,:,c)'*W(:,:,c);
            varphi(c,:) = diag(HW(:,:,c));  % 局部节点上传压缩信息
        end

        psi = reshape(sum(abs(HW).^2,2),[Nlu,Nsat]).';
        
        % 更新全局变量
        gamma = (vecnorm(varphi).^2) ./ (sum(psi) -vecnorm(varphi).^2 + sigma2);
        Y = (sqrt(1+gamma)./(sum(psi) + sigma2)).*varphi;
        R = sum(log2(1+gamma));

    end
end

function weight = init(prm)
    % 初始化变量
    Nt = prm.nTxRFchains; % 总天线数=RF链路数×卫星数
    Nu = prm.nLEOUser;
    w = rand(Nt,Nu)+1i*rand(Nt,Nu);
    p = sqrt(Nu/trace(w'*w));
    weight = p*w;

end

function x = ADMM(A,b,Hg,t)
    rho = 0.5;
    [N,~]=size(A);
    [M,~,K]=size(Hg);
    A = sparse(A);
    I = sparse(eye(N));

    z = zeros(N,1,K+1);
    u = zeros(N,1,K+1);
    while(1)
        x = (A + K*rho*I)\(b + rho*sum(z+u,3));
        % 干扰约束
        for i = 1:K
            zeta = x - u(:,:,i);
            z(:,:,i) = QCQP1(zeta,Hg(:,:,i),t(i),'IEQ');
            u(:,:,i) = u(:,:,i) + z(:,:,i) - x;
        end
        % 功率约束
        zeta = x - u(:,:,K+1);
        z(:,:,K+1) = QCQP1(zeta,eye(M),t(K+1),'EQ');
        u(:,:,K+1) = u(:,:,K+1) + z(:,:,K+1) - x;
        if norm(sum(z-x,3)) < 0.01
            break
        end
    end
end

function z = QCQP1(zeta,B,t,flag)
    Nlu = size(B);
    C = kron(sparse(eye(Nlu)),B);
    if ((zeta'*C*zeta) <= t) && strcmp(flag,'IEQ')
        z = zeta;
    else
        [Q,D] = eigs(C);
        d = diag(D);
        zeta = Q'*zeta;
        % 求解μ
        func = @(u) sum((d.*(abs(zeta).^2))./((1+u*d).^2)) - t;
        u = fzero(func,0);
        % 计算z
        z = (eye(size(D)) + u*D)\zeta;
        z = Q*z;
    end
end