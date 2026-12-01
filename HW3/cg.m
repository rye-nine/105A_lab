% TAKEN FROM NOTES

function [x, iter] = cg(A, b, x0, N, tol)
    % Conjugate gradient method to solve Ax = b
    % A: symmetric and positive definite coefficient matrix
    % b: source vector
    % x0: initial guess
    % N: maximum number of iterations
    % tol: relative residual tolerance
    
    n = length(b);
    
    if nargin < 3 || isempty(x0)
        x0 = zeros(n,1);
    end
    if nargin < 4 || isempty(N)
        N = n;
    end
    if nargin < 5 || isempty(tol)
        tol = 1.0e-8;
    end
    
    r = b - A*x0;
    v = r;
    x = x0;
    iter = 0;
    bnorm = norm(b,2);
    if bnorm == 0
        bnorm = 1;
    end
    
    while norm(r,2)/bnorm > tol && iter < N
        Av = A*v;
        t = (r'*r)/(v'*Av);
        x = x + t*v;
        r_new = r - t*Av;
        s = (r_new'*r_new)/(r'*r);
        v = r_new + s*v;
        r = r_new;
        iter = iter + 1;
    end
    if norm(r,2)/bnorm > tol
        disp('Did not converge.');
    end
end
