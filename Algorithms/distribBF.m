function W = distribBF(prm,H)
    % MMSE初始预编码
    Nsat = prm.nSatellites;
    Nt = prm.nTxRFchains;
    Nu = prm.nUser;
    sigma2 = (db2pow(prm.snr))^(-1);    % 噪声
    Pmax = 1*Nu;

    % 初始化变量W0和全局变量varphi0, gamma0, y0
    W = zeros(Nt,Nu,Nsat);
    for c = 1:Nsat
        W(:,:,c) = MMSE(prm,H(:,:,c));
    end
    psi = pagemtimes(pagectranspose(H),W);     % 计算局部变量
    varphi = sum(psi,3);        % 更新全局变量
    varphi_square = abs(varphi).^2;
    gamma = diag(varphi_square)./(sum(varphi_square,2)-diag(varphi_square)+sigma2);
    y = (sqrt(gamma + ones(Nu,1)).*diag(abs(varphi)))./(sum(varphi_square,1).' + sigma2);

    t = 0;
    W0 = W;
    % while (1)
    %     for c = 1:Nsat
    %         delta_phi = varphi-psi(:,:,c);
    %         yphi = diag(2*sqrt(1+gamma).*y)-2*(y.^2).'.*delta_phi;
    %         beta = vec(H(:,:,c)*yphi)';
    %         A = kron(diag(y.^2),H(:,:,c)*H(:,:,c)');
    %         cvx_begin quiet
    %             variable wc(Nu*Nt,1) complex
    %             maximize real(beta*wc)-quad_form(wc,A)
    %             subject to
    %                 sum_square_abs(wc) <= Pmax;
    %         cvx_end
    % 
    %         W(:,:,c) = reshape(wc,[Nt,Nu]);
    %     end
    % 
    %     psi = pagemtimes(pagectranspose(H),W);     % 计算局部变量
    %     varphi = sum(psi,3);        % 更新全局变量
    %     varphi_square = abs(varphi).^2;
    %     gamma1 = diag(varphi_square)./(sum(varphi_square,2)-diag(varphi_square)+sigma2);
    %     y = (sqrt(gamma1 + ones(Nu,1)).*diag(abs(varphi)))./(sum(varphi_square,1).' + sigma2);
    %     if norm(gamma1-gamma) < 0.1
    %         break;
    %     else
    %         disp(norm(gamma1-gamma));
    %         gamma = gamma1;
    %         t = t + 1;
    %     end
    % end
    while(1)
        for c = 1:Nsat
            delta_phi = varphi-psi(:,:,c);
            yphi = diag(2*sqrt(1+gamma).*y)-2*(y.^2).'.*delta_phi;
            beta = vec(H(:,:,c)*yphi)';
            A = kron(diag(y.^2),H(:,:,c)*H(:,:,c)');
            cvx_begin quiet
                variable wc(Nu*Nt,1) complex
                maximize real(beta*wc)-quad_form(wc,A)
                subject to
                    sum_square_abs(wc) <= Pmax;
            cvx_end
    
            W(:,:,c) = reshape(wc,[Nt,Nu]);
    
            psi = pagemtimes(pagectranspose(H),W);     % 计算局部变量
            varphi = sum(psi,3);        % 更新全局变量
            varphi_square = abs(varphi).^2;
            gamma = diag(varphi_square)./(sum(varphi_square,2)-diag(varphi_square)+sigma2);
            y = (sqrt(gamma + ones(Nu,1)).*diag(abs(varphi)))./(sum(varphi_square,1).' + sigma2);
            % if norm(gamma1-gamma) < 0.1
            %     break;
            % else
            %     disp(sum(log2(1+gamma1)));
            %     gamma = gamma1;
            %     t = t + 1;
            % end
        end
        disp(sum(log2(1+gamma)));
    end
end

function weight = MMSE(prm,h)
    % 初始化变量
    Nt = prm.nTxRFchains; % 总天线数=RF链路数×卫星数
    Nu = prm.nUser;
    % w = zeros(Nt,Nu);              % 初始化波束成形矩阵
    
    % H = h*h';
    % for k = 1:Nu
    %     w(:,k) = (H + 1/db2pow(prm.snr)*eye(Nt))\h(:,k);
    % end
    w = rand(Nt,Nu)+j*rand(Nt,Nu);
    
    p = sqrt(Nu/trace(w'*w));
    weight = p*w;

end