% TAKEN FROM THE NOTES

function [x, pset] = gs(A, b, x0, N, tol)
    % Gauss-Seidel iterative method to solve Ax = b
    % A: coefficient matrix
    % b: source vector
    % x0: initial guess
    % N: maximum number of iterations
    % tol: tolerance for convergence
    
    n = length(b);
    
    if nargin < 3 || isempty(x0)
        x0 = zeros(n,1);
    end
    if nargin < 4 || isempty(N)
        N = 30;
    end
    if nargin < 5 || isempty(tol)
        tol = 1.0e-8;
    end
    
    pset = zeros(n,N+1);
    if size(x0,2) ~= 1
        x0 = x0';
    end
    pset(:,1)=x0;
    for k = 1:N
        x=pset(:,k);
        for i = 1:n
            sum1 = A(i,1:i-1)*x(1:i-1);
            sum2 = A(i,i+1:n)*x(i+1:n);
            x(i) = (b(i) - sum1 - sum2)/A(i,i);
        end

        if norm(x - pset(:,k),inf) < tol
            fprintf('Converged in %d iterations.\n',k);
            pset = pset(:,1:k+1);
            pset(:,k+1) = x;
            return;
        end
        
        pset(:,k+1) = x;
    end
    warning('Did not converge within the maximum number of iterations.');
end
