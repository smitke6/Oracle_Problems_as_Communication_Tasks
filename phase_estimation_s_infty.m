clc;
clearvars;
addpath('QetLab');

n = 8;
N = 2^n;
t = 8;
T = 2^t;

X = [0 1;
    1 0];

% Construct the inverse Fourier transform W
W = zeros(T);
for k = 0:T-1
    for l = 0:T-1
        W(k+1,l+1) = exp(-2*pi*1i*k*l/T);
    end
end
W = W/sqrt(T);

% Compute the matrices rho_Y^{j,2}
rho_Y_j2 = cell(2^n,1);
rho_Y_j = cell(2^n,1);
S_rho_Yj = zeros(2^n,1);
H_Y_j = zeros(2^n,1);

for j = 0 : 2^n-1
    rho_Y_j2{j+1} = zeros(T);
    for k = 1:T
        for l = 1:T
            if k == l
                rho_Y_j2{j+1}(k,l) = 1/T;
            else
                a = 2*pi*1i*(k-l)/N;
                rho_Y_j2{j+1}(k,l) = (exp(a*(j+1))-exp(a*j))/(a*T);
            end
        end
    end
    rho_Y_j{j+1} = W*rho_Y_j2{j+1}*W';
    S_rho_Yj(j+1) = Entropy(rho_Y_j{j+1});
    H_Y_j(j+1) = Entropy(diag(diag(rho_Y_j{j+1})));
end

rho_Y = zeros(T);
for j = 1:N
    rho_Y = rho_Y + rho_Y_j{j};
end
rho_Y = rho_Y/N;
% Find information-theoretic quantities
S_rho_Y = Entropy(rho_Y);
H_Y = Entropy(diag(diag(rho_Y)));

H_Y_J = sum(H_Y_j)/N;
chi = S_rho_Y - sum(S_rho_Yj)/N;
I_J_Y = H_Y - H_Y_J;
D_Y = chi - I_J_Y;

disp('H(Y) = ');
disp(H_Y);
disp('S(rho_Y) = ');
disp(S_rho_Y);

disp('H(Y|J) = ');
disp(H_Y_J);
disp('chi = ');
disp(chi);
disp('I(J;Y) = ');
disp(I_J_Y);
disp('D_Y = ');
disp(D_Y);