% TAKEN FROM THE NOTES

function [x, pset] = gswsor(A, b, omega, x0, N, tol)
    % Gauss-Seidel iterative method with SOR to solve Ax = b
    % A: coefficient matrix
    % b: source vector
    % omega: relaxation parameter
    % x0: initial guess
    % N: maximum number of iterations
    % tol: tolerance for convergence
    
    n = length(b);
    
    if nargin < 3 || isempty(omega)
        omega = 1; % Default to standard Gauss-Seidel
    end
    if nargin < 4 || isempty(x0)
        x0 = zeros(n,1);
    end
    if nargin < 5 || isempty(N)
        N = 100;
    end
    if nargin < 6 || isempty(tol)
        tol = 1.0e-8;
    end
    
    pset = zeros(n,N+1);
    if size(x0,2) ~= 1
        x0 = x0';
    end
    pset(:,1) = x0;
    
    for k = 1:N
        x = pset(:,k);
        for i = 1:n
            sum1 = A(i,1:i-1)*x(1:i-1);
            sum2 = A(i,i+1:n)*x(i+1:n);
            x_gs = (b(i) - sum1 - sum2)/A(i,i);
            
            x(i) = (1 - omega)*x(i) + omega*x_gs;
        end

        if norm(x - pset(:,k),inf) < tol
            fprintf('Converged in %d iterations.\n', k);
            pset(:,k+1) = x;
            pset = pset(:,1:k+1);
            return;
        end
        
        pset(:,k+1) = x;
    end
    warning('Did not converge within the maximum number of iterations.');
end