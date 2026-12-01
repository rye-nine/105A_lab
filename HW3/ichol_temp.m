% taken from notes

function L = ichol_temp(A, tol)
    % Incomplete Cholesky factorization with the sparsity pattern of A
    % Input: 
    %   A - Symmetric and positive definite matrix
    %   tol - Drop tolerance (default value: 0)
    % Output: 
    %   L - Incomplete Cholesky factor
    
    if nargin < 2 || isempty(tol)
        tol = 0;
    end

    n = size(A,1);
    
    L = sparse(n,n);
    
    % Incomplete Cholesky algorithm
    for i = 1:n
        
        pivot = A(i,i) - L(i,:)*L(i,:)';
        if pivot <= 0
            error('Incomplete Cholesky encountered a nonpositive pivot.');
        end
        L(i,i) = sqrt(pivot);
        
        for j = find(A(i+1:end,i))' + i
            lij = (A(j,i) - L(j,:)*L(i,:)')/L(i,i);
            if abs(lij) > tol
                L(j,i) = lij;
            end
        end
    end
end
