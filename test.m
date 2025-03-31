clc,clear;
close all;
% load data
load('matlab.mat');
% judge semidefinite matrix
[U,V]=eig(A);
v=diag(V);
% for cvx solver
A = (A  + A')/2; 
N = length(ti);
% linear term
b = 10000*(randn(N,1)+1i*randn(N,1));
% cvx solve QCQP
tic
cvx_begin quiet
variable w(N,1) complex
minimize (real(w'*A*w)+real(b'*w))
subject to
    w'*w<=N
cvx_end
toc
% plot norm(x(\lambda))^2
lamda=1:10:1e4;
y = zeros(length(lamda),1);
 for i =1:length(lamda)
    y(i)=norm(-1/2*inv(A+lamda(i)*eye(size(A)))*b)^2;
 end
 figure
 hold on
 plot(lamda,y,'b-','linewidth',1.5);
 xlabel('$\lambda$','Interpreter','latex');
 ylabel('$\|-\frac{1}{2}(\mathbf{A}+\lambda\mathbf{I})^{-1}\mathbf{b}\|^2$','Interpreter','latex')
 plot([lamda(1),lamda(end)],[N,N],'r-.','linewidth',1.5)
 grid on
 box on
 set(gca,'fontsize',11)
 %% bisection method for optimal lambda and x
 tic
 a1 = 0;        % 二分法的搜索区间为[a1 b1]
 b1 = 1e5;
 c1 = (a1+b1)/2;
 dis = b1-a1;   % 若区间足够小，停止迭代
 max_num=1e3;
 while (dis>1e-3)
     if norm(-1/2*inv(A+c1*eye(size(A)))*b)^2-N>0
         a1=c1;
     else
         b1=c1;
     end
     c1 = (a1+b1)/2;
     dis=b1-a1;
 end
 x1 = -1/2*inv(A+c1*eye(size(A)))*b;
 disp(real(x1'*A*x1)+real(b'*x1))
 
 toc
 norm(x1-w)/norm(w)