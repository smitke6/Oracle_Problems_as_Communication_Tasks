clc;
clearvars;
addpath('QetLab');

% General definitions
n = 2;
N = 2^n;
H = [1 1; 1 -1]/sqrt(2);
Hn = H;
for i = 2:n
    Hn = kron(Hn,H);
end

psi0 = zeros(2*N,1);
psi0(2) = 1;
% TEMP: TRY A RANDOM INITIAL STATE
% psi_rand_n = rand(N,1) +1i*rand(N,1);
% psi_rand_n = psi_rand_n / norm(psi_rand_n);
% psi_rand_other = rand(2,1) +1i*rand(2,1);
% psi_rand_other = psi_rand_other / norm(psi_rand_other);
% psi_rand_other = [0; 1];
% psi0 = kron(psi_rand_n,psi_rand_other);

% DJ: construct function f
% represent f using vector with N binary entries, where f(i) is the value f
% yields for the binary string i-1
% Idea: the columns go over all possible inputs. start with the two 
% balanced functions, and then go over all possible N/2 subsets.

num_balanced_inputs = nchoosek(N,N/2);

F_balanced = zeros(N, num_balanced_inputs);
F_constant = zeros(N, 2);
F_constant(:,2) = ones(N,1);
comb = nchoosek(1:N, N/2);
for i = 1:size(comb,1)
    F_balanced(comb(i,:), i)=1;
end

%% Go over all input functions f
pr_v_f_constant = zeros(2*N, 2);
pr_v_f_balanced = zeros(2*N, num_balanced_inputs);

rho_constant = zeros(2*N,2*N);
rho_balanced = zeros(2*N,2*N);

F_size = num_balanced_inputs+2;

% Go over the constant input functions
for input = 1:2
    
    f = F_constant(:,input);

% Now, construct Uf as follows.
% As a function, Uf gets as an input n+1 bits, (x,y), where x is n bits and
% y is a single bit. Uf(x,y) = (x,y+f(x)), where the addition is modulu 2.
% As a gate, all we have to do is construct a permutation matrix s.t. the
% j-th column has a 1 in the i-th row, iff Uf(j-1)=i-1, where i,j go from 1
% to 2^(n+1)=2*N.

    Uf = zeros(2*N);
    for x = 0:(N-1)
        for y = 0:1
            j = 2*x+y +1;
            i = 2*x + mod(y+f(x+1), 2) +1;
            Uf(i,j)=1;
        end
    end

    % Quantum circuit without W
    V = kron(Hn,H);
    W = kron(Hn,eye(2));
    T = W*Uf*V;
    psi = T*psi0;
    rho_constant = rho_constant + psi*psi';

    f_temp = zeros(F_size);
    f_temp(input,input) = 1;
    
    for out = 1:2*N
        % recall 'out' really represents out-1
        v = zeros(2*N,1);
        v(out)=1;
        pr_v_f_constant(out,input) = psi'*(v*v')*psi;
    end
end
rho_constant = rho_constant / 2;

% Go over the balanced input functions
for input = 1:num_balanced_inputs
    
    f = F_balanced(:,input);

% Now, construct Uf as follows.
% As a function, Uf gets as an input n+1 bits, (x,y), where x is n bits and
% y is a single bit. Uf(x,y) = (x,y+f(x)), where the addition is modulu 2.
% As a gate, all we have to do is construct a permutation matrix s.t. the
% j-th column has a 1 in the i-th row, iff Uf(j-1)=i-1, where i,j go from 1
% to 2^(n+1)=2*N.

    Uf = zeros(2*N);
    for x = 0:(N-1)
        for y = 0:1
            j = 2*x+y +1;
            i = 2*x + mod(y+f(x+1), 2) +1;
            Uf(i,j)=1;
        end
    end

    % Quantum circuit without W
    V = kron(Hn,H);
    W = kron(Hn,eye(2));
    T = W*Uf*V;
    psi = T*psi0;

    f_temp = zeros(F_size);
    f_temp(input+2,input+2) = 1;

    rho_balanced = rho_balanced + psi*psi';
    
    for out = 1:2*N
        % recall 'out' really represents out-1
        v = zeros(2*N,1);
        v(out)=1;
        pr_v_f_balanced(out,input) = psi'*(v*v')*psi;
    end
    
end

rho_balanced = rho_balanced / num_balanced_inputs;
rho = (rho_constant + rho_balanced) / 2;

P_balanced = kron([1 0; 0 0],rho_balanced);
P_constant = kron([0 0; 0 1],rho_constant);
rho_JY = (P_balanced + P_constant)/2;

%% Compute pr_v_j, entropies and information
pr_v_constant = mean(pr_v_f_constant,2);
pr_v_balanced = mean(pr_v_f_balanced,2);

H_Y_constant = -sum(pr_v_constant .* log2(pr_v_constant));
H_Y_balanced = -sum(pr_v_balanced .* log2(pr_v_balanced));
H_Y_J = (H_Y_constant + H_Y_balanced) / 2;

rho_diag = diag(rho);
H_Y = -sum(rho_diag.*log2(rho_diag));
I_J_Y = H_Y - H_Y_J;

S = Entropy(rho);
S_const = Entropy(rho_constant);
S_balan = Entropy(rho_balanced);
chi = S - (S_const+S_balan)/2;
D = chi - I_J_Y;
Coherence = H_Y - S;

% Display results
disp('H(Y) = ');
disp(H_Y);
disp('S(rho_Y) = ');
disp(S);
disp('C(rho_Y) = ');
disp(Coherence);
disp('H(Y|J) = ');
disp(H_Y_J);
disp('chi = ');
disp(chi);
disp('I(J;Y) = ');
disp(I_J_Y);
disp('D = ');
disp(D);
disp('S_const = ');
disp(S_const);
disp('S_balan = ');
disp(S_balan);
disp('1/2*||rho_b-rho_c||_1 =');
disp(norm(eig(rho_balanced-rho_constant),1)/2);
disp('<rho_b*rho_c> =');
disp(trace(rho_balanced*rho_constant));
disp('S(rho_Y)-S(rho_b)/2 =');
disp(S-S_balan/2);
