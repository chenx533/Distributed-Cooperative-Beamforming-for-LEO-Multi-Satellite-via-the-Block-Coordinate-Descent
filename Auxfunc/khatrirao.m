function K = khatrirao(A,B)
%KHATRIRAO - Khatri–Rao 积
%   此 MATLAB 函数 为矩阵 A 和 B 的 Khatri–Rao 积。如果 A 是 m×n 矩阵，而 B 是
%   p×n 矩阵，则 khatrirao(A,B) 是通过获取矩阵 A 元素与矩阵 B 元素之间按列进行kron
%   积而形成的一个m*p×n 矩阵。
%   
%   语法
%     K = KHATRIRAO(A,B)
%   
%   输入参数
%     A,B - 输入矩阵
%       标量 | 向量 | 矩阵
%
%   See also KRON

    nrow_A = size(A,1);
    nrow_B = size(B,1);
    AA = repelem(A,nrow_B,1);
    BB = repmat(B,nrow_A,1);
    K = AA.*BB;
    
end