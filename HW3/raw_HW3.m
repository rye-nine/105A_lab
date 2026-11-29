clear;
clc;

A = diag(4*ones(5,1)) + diag(-1*ones(4,1),1) + diag(-1*ones(4,1),-1);
b = transpose([-1 5 10 -3 7]);
x_0 = transpose([0,0,0,0,0]);
disp(A)

% utilize jacobi method:
[x_1, pset_1] = j(A,b, x_0,200, 10e-8);
disp(x_1)
disp(pset_1)

[x_2, pset_2] = gs(A, b, x_0, 200, 10e-8);
disp(x_1)
disp(pset_1)

D = diag(4 * ones(5,1));
L = -1 * (tril(A) - D);
U =  transpose(L);
% verify:
A == D - L - U

T_g = inv(D-L) * U

eig(T_g)
