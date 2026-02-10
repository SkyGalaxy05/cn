function k = multgeo(A, lambda, toll)
% MULTGEO Calcola la molteplicità geometrica di un autovalore lambda
% Input:
%   A: matrice quadrata reale o complessa
%   lambda: scalare complesso (autovalore)
%   toll: soglia per considerare nullo un elemento diagonale
% Output:
%   k: dimensione dell'autospazio (molteplicità geometrica)

    [n, ~] = size(A);
    
    % Creiamo la matrice B = A - lambda*I
    B = A - lambda * eye(n);
    
    % Eseguiamo la fattorizzazione LU di B
    % Usiamo [L, U, P] per gestire il pivoting parziale
    [~, U, ~] = lu(B);
    
    % Contiamo gli elementi diagonali di U che sono in modulo < toll
    % La molteplicità geometrica è la dimensione dello spazio nullo,
    % che corrisponde al numero di pivot "nulli" nella U.
    diag_U = abs(diag(U));
    k = sum(diag_U < toll);
    

end
