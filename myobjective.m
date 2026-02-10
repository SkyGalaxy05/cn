function [f, g] = myobjective(z, A)
% MYOBJECTIVE Calcola f_A(z) e g_A(z) gestendo la singolarità
% Riferimento: 

    [n, ~] = size(A);
    B = A - z * eye(n);
    
    % 1. Fattorizzazione LU
    [L, U, P] = lu(B);
    
    % 2. Calcolo f_A(z) = det(B)
    % Calcolo det(P) basato sul numero di scambi
    perm = P * (1:n)'; 
    scambi = 0;
    for i = 1:n
        while perm(i) ~= i
            t = perm(i);
            temp = perm(t);
            perm(t) = perm(i);
            perm(i) = temp;
            scambi = scambi + 1;
        end
    end
    detP = (-1)^scambi;
    
    detU = prod(diag(U));
    f = detU / detP;
    
    % --- GESTIONE SINGOLARITÀ PER g_A(z) ---
    
    % Se un pivot è praticamente zero, la matrice è singolare.
    % Significa che z è un autovalore esatto.
    % In questo caso, (A-zI)^-1 esplode, la traccia esplode,
    % quindi g = 1/traccia deve tendere a 0.
    min_pivot = min(abs(diag(U)));
    
    if min_pivot < 1e-15
        g = 0; % Siamo alla soluzione, stop spostamenti
        return;
    end
    
    % 3. Calcolo g_A(z) = 1/trace(B^-1)
    
    % Disattiviamo temporaneamente i warning per matrici mal condizionate
    % perché è normale che lo siano vicino alla soluzione.
    warning('off', 'MATLAB:singularMatrix');
    warning('off', 'MATLAB:nearlySingularMatrix');
    warning('off', 'MATLAB:illConditionedMatrix');
    
    try
        % Invertiamo B usando la LU: B^-1 = U^-1 * L^-1 * P
        InvB = U \ (L \ P);
        
        tr = sum(diag(InvB));
        
        if abs(tr) < eps
            g = 1e16; % Evita divisione per zero se traccia nulla (raro)
        else
            g = 1 / tr;
        end
    catch
        % Fallback estremo se l'inversione fallisce catastroficamente
        g = 0; 
    end
    
    % Riattiviamo i warning
    warning('on', 'MATLAB:singularMatrix');
    warning('on', 'MATLAB:nearlySingularMatrix');
    warning('on', 'MATLAB:illConditionedMatrix');

end