function [lambda, m, flag] = multalg(A, lambda0, toll, it, maxit)
% MULTALG Calcola autovalore e molteplicità algebrica
% Input:
%   A: matrice analisi
%   lambda0: guess iniziale
%   toll: tolleranza arresto
%   it: iterazioni iniziali Newton standard
%   maxit: iterazioni massime Newton modificato
% Output:
%   lambda: autovalore raffinato
%   m: molteplicità algebrica stimata
%   flag: 1 successo, 0 fallimento

    flag = 0;
    lambda = lambda0;
    z = lambda0;
    
    % Contatore totale chiamate a myobjective (limite 10*maxit)
    call_count = 0;
    max_total_calls = 10 * maxit;
    
    steps = zeros(it, 1); % Per salvare gli step |s_k|
    
    % --- FASE 1: Newton Standard (it passi) ---
    for k = 1:it
        [~, g] = myobjective(z, A);
        call_count = call_count + 1;
        
        s = g; % Newton standard, m=1. Nota: update è +g (vedi note sopra)
        z_new = z + s;
        
        steps(k) = abs(s);
        
        % Check convergenza anticipata
        if abs(s) < toll
            m = 1;
            lambda = z_new;
            flag = 1;
            return;
        end
        z = z_new;
    end
    
    % Se non ha convergiuto, stimiamo m.
    
    % --- FASE 2: Stima di m ---
    % Usiamo gli ultimi due passi: ratio ~ (m-1)/m => m ~ 1 / (1 - ratio)
    if it >= 2
        ratio = steps(end) / steps(end-1);
        % Evitiamo divisione per zero o ratio > 1 (divergenza)
        if ratio >= 1 || ratio < 0
             m_guess = 1; % Fallback
        else
             val = 1 / (1 - ratio);
             m_guess = round(val);
        end
    else
        m_guess = 1;
    end
    
    if m_guess < 1, m_guess = 1; end
    m = m_guess;
    
    % --- FASE 3: Newton Modificato ---
    % Proviamo con m, poi m+1, m+2... finché non finiamo i tentativi globali
    
    while call_count < max_total_calls
        
        % Ripartiamo da lambda0 per ogni tentativo di m 
        z = lambda0; 
        success_inner = false;
        
        for k = 1:maxit
            if call_count >= max_total_calls
                break;
            end
            
            [~, g] = myobjective(z, A);
            call_count = call_count + 1;
            
            % Step Newton modificato: z = z + m*(-f/f') = z + m*g
            s = m * g; 
            z_new = z + s;
            
            if abs(s) < toll % Criterio soddisfatto
                lambda = z_new;
                flag = 1;
                return; % Uscita con successo
            end
            
            z = z_new;
        end
        
        % Se usciamo dal ciclo senza successo, incrementiamo m
        m = m + 1;
    end
    
    % Se arriviamo qui, abbiamo esaurito le chiamate
    flag = 0;
    lambda = z; % Restituiamo l'ultimo valore calcolato
end
