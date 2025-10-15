clc;
clearvars;
addpath('QetLab');

%% This code only computes the entropy of rho_Y for t instances
n = 3;
t = 9;
p0 = 2^(-n);
%p0 = 0.5;

p_nonzero = (1-p0) / (2^n-1);

% Generate all t*n binary matrices
num_mat = 2^(t*n);

v = (1:num_mat)-1;
A = dec2bin(v)' - '0'; %'// Or use: decimalToBinaryVector(v)';
A = gf(reshape(A,t,n,num_mat));

% Compute all eigenvalues
lambda = zeros(num_mat,1);
nullity = zeros(num_mat,1);

for i = 1:num_mat
    nullity(i) = n-rank(A(:,:,i));
    lambda(i) = p0/num_mat + p_nonzero / 2^((n-1)*t) * (2^nullity(i) -1);
end

lambda = lambda(lambda > 0);
S = -sum(lambda .* log2(lambda));

H_Y_J = n - 1 + p0;
I_J_Y = S - t*H_Y_J;

disp('H(Y_t) = S(rho_Y(t)) = ');
disp(S);
disp('H(Y_t|J) = ');
disp(t*H_Y_J);
disp('chi = I(J;Y) = ');
disp(I_J_Y);

%disp(sum(lambda));
[GC,GR] = groupcounts(nullity); 