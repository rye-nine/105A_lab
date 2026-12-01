clear;
clc;

% Declare all preliminaries 
A = diag(4*ones(5,1)) + diag(-1*ones(4,1),1) + diag(-1*ones(4,1),-1);
b = transpose([-1 5 10 -3 7]);
x_0 = transpose([0,0,0,0,0]);

% Determine T_g and T_j, as well as convergence

% We decompose A into A = D - L - U so we can find T_g
D = diag(4 * ones(5,1));
L = -1 * (tril(A) - D);
U =  transpose(L);
% verify that we have the correct D, L, and U
disp(A == D - L - U)

% Compute T_g and T_j
T_g = inv(D-L) * U;
T_j = inv(D) * (L+U);

% Compute spectrial radius of T_g and T_j:
pTg = max(abs(eig(T_g)));
pTj = max(abs(eig(T_j)));
disp("Spectral radius of T_g:")
disp(pTg)
disp("Spectral radius of T_j:")
disp(pTj)


% Utilize the Jacobi method:
[x_1, pset_1] = j_temp(A,b, x_0,200, 10e-8);
disp("Jacobi method: x = ")
disp(x_1)

% Utilize the Gauss-Seidel method
[x_2, pset_2] = gs(A, b, x_0, 200, 10e-8);
disp("Gauss-Seidel method: x = ")
disp(x_2)

% Visualize the iteration errors of each method
figure;
r1 = vecnorm(pset_1(:,2:end) - pset_1(:,1:end-1),2);
r2 = vecnorm(pset_2(:,2:end) - pset_2(:,1:end-1),2);
semilogy(r1,'o'); hold on; grid on; box on;
semilogy(r2,'+'); 
legend({'Jacobi method','Gauss-Seidel method'});
title('$l_\infty$-error plot','interpreter','latex');
xlabel('N'); ylabel('error');
hold off;

% Determine optimal choice of omega:
w_opt = 2 / (1 + sqrt(1-pTg));
disp("Optimal omega:")
disp(w_opt)

% Use Gauss-Seidel method with SOR = omega, omega/2, and 2 * omega
[x_3, pset_3] = gswsor(A, b, w_opt, x_0, 200, 10e-8);
disp("Using optimal omega:")
disp(x_3)

[x_4, pset_4] = gswsor(A, b, w_opt / 2, x_0, 200, 10e-8);
disp("Using omega/2:")
disp(x_4)

[x_5, pset_5] = gswsor(A, b, 2 * w_opt, x_0, 200, 10e-8);
disp("Using 2*omega:")
disp(x_5)

% Visualize the convergence of each omega

figure;
r3 = vecnorm(pset_3(:,2:end) - pset_3(:,1:end-1),2);
r4 = vecnorm(pset_4(:,2:end) - pset_4(:,1:end-1),2);
r5 = vecnorm(pset_5(:,2:end) - pset_5(:,1:end-1),2);
semilogy(r3,'o'); hold on; grid on; box on;
semilogy(r4,'+'); 
semilogy(r5, '*')
legend({'\omega','\omega / 2', '2 \omega '});
title('$l_\infty$-error plot','interpreter','latex');
xlabel('N'); ylabel('error');


%% Question 2:

clear;
clc;

% Create preliminaries
A = [1 5 1 0 0;
     1 1 5 0 0; 
     0.1 0.1 10e-5 0 0;
     0.1 0.1 0 10e-5 0;
     0 0 0 0 10e-5];

x_0 = transpose([0,0,0,0,0]);
tol = 10e-12;

b = transpose([1 1 1 1 1]);

ATA = transpose(A) * A;

ATb = transpose(A) * b;

disp("Using conjugate gradient method with NO preconditioner:")
% Utilize conjugate gradient method without a preconditioner
[x_1, iter_1] = cg(ATA, ATb, x_0, 200, tol);
condATA = cond(ATA); % Compute condition number with standard norm
disp("Condition number of ATA:")
disp(condATA)
disp("x_1 = ")
disp(x_1)
disp("Number of iterations:")
disp(iter_1)


% Utilize conjugate gradient method with Jacobi preconditioner:
disp("Using conjugate gradient method with Jacobi preconditioner:")
C_j = spdiags(sqrt(diag(ATA)), 0, 5, 5);
jc_A = inv(C_j) * ATA * transpose(inv(C_j));
disp("Condition number of ATA with Jacobi preconditioner:")
disp(cond(jc_A)) % Compute condition number with standard norm
jc_b = inv(C_j) * ATb;
[x_2, iter_2] = cg(jc_A, jc_b, x_0, 200, tol);
disp("x_2 = ")
disp(x_2)
disp("Actual solution = ") % actual solution to ATAx = ATb
disp(transpose(inv(C_j)) * x_2)
disp("Number of iterations:")
disp(iter_2)

% Utilize conjugate gradient method with incomplete cholesky factorization:

C_ichol = ichol_temp(ATA, 10e-12);
ichol_A = inv(C_ichol) * ATA * transpose(inv(C_ichol));
disp("Condition number of ATA with incomplete Cholesky preconditioner:")
disp(cond(ichol_A))
ichol_b = inv(C_ichol) * ATb;
[x_3, iter_3] = cg(ichol_A, ichol_b, x_0, 200, tol);
disp("x_3 = ")
disp(x_3)
disp("Actual solution = ")
disp(transpose(inv(C_ichol)) * x_3)
disp("Number of iterations:")
disp(iter_3)

