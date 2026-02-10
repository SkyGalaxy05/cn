% TEST_PROGETTO
% Script per la sperimentazione delle funzioni multgeo e multalg
% Genera matrici test A = Q' J Q con autovalori e molteplicità note.

clc; clear; close all;

fprintf('--- INIZIO SPERIMENTAZIONE ---\n\n');

% Parametri generali
toll_geo = 1e-5;
toll_alg = 1e-6;
it_start = 5;
maxit = 50;

%% TEST 1: Molteplicità bassa (m_alg=2, m_geo=1)
% Creiamo un blocco di Jordan J_2(3) -> lambda=3, alg=2, geo=1
lambda_target = 3;
J = [3 1; 
     0 3];
n = size(J, 1);

% Matrice ortogonale Q random (via QR)
Rnd = randn(n);
[Q, ~] = qr(Rnd);
A = Q' * J * Q;

fprintf('TEST 1: Blocco Jordan 2x2, Lambda=%d (Atteso: Alg=2, Geo=1)\n', lambda_target);

% 1. Test Geometrica
k = multgeo(A, lambda_target, toll_geo);
fprintf('  mult_geo calcolata: %d (Attesa: 1)\n', k);

% 2. Test Algebrica
% Perturbiamo leggermente il punto di partenza
lambda0 = lambda_target + 0.1 + 0.1i; 
[lam_calc, m, flag] = multalg(A, lambda0, toll_alg, it_start, maxit);

fprintf('  mult_alg calcolata: %d (Attesa: 2)\n', m);
fprintf('  Lambda calcolato: %.6f + %.6fi\n', real(lam_calc), imag(lam_calc));
fprintf('  Flag successo: %d\n\n', flag);

%% TEST 2: Molteplicità alta e mista (m_alg=5, m_geo=2)
% Creiamo matrice 5x5 con lambda=2.
% Blocchi: J_3(2) e J_2(2).
% m_geo = numero di blocchi = 2.
% m_alg = somma dimensioni = 3 + 2 = 5.

lambda_target = 2;
% Blocco J_3(2)
J1 = [2 1 0; 
      0 2 1; 
      0 0 2];
% Blocco J_2(2)
J2 = [2 1; 
      0 2];

% Costruiamo J diagonale a blocchi
J = blkdiag(J1, J2);
n = size(J, 1);

Rnd = randn(n);
[Q, ~] = qr(Rnd);
A = Q' * J * Q;

fprintf('TEST 2: Due blocchi Jordan (3x3 e 2x2), Lambda=%d (Atteso: Alg=5, Geo=2)\n', lambda_target);

% 1. Test Geometrica
k = multgeo(A, lambda_target, 1e-4); % Tolleranza un po' più alta per matrici più grandi
fprintf('  mult_geo calcolata: %d (Attesa: 2)\n', k);

% 2. Test Algebrica
lambda0 = lambda_target + 0.2 - 0.1i; 
[lam_calc, m, flag] = multalg(A, lambda0, toll_alg, it_start, maxit);

fprintf('  mult_alg calcolata: %d (Attesa: 5)\n', m);
fprintf('  Lambda calcolato: %.6f + %.6fi\n', real(lam_calc), imag(lam_calc));
fprintf('  Flag successo: %d\n', flag);

% Controllo Diagonalizzabilità
if m == k
    fprintf('  Risultato: Matrice Diagonalizzabile per questo autovalore.\n');
else
    fprintf('  Risultato: Matrice NON Diagonalizzabile (m_alg != m_geo).\n');
end
fprintf('\n');

%% TEST 3: Autovalori Distinti (Caso Semplice)
% Diagonale pura
lambda_vals = [1, 5, -2];
J = diag(lambda_vals);
n = 3;
[Q, ~] = qr(randn(n));
A = Q' * J * Q;

fprintf('TEST 3: Autovalori distinti (Diagonalizzabile)\n');
for val = lambda_vals
    k = multgeo(A, val, toll_geo);
    [~, m, ~] = multalg(A, val + 0.1, toll_alg, it_start, maxit);
    fprintf('  Lambda=%d -> Geo: %d, Alg: %d \n', val, k, m);
end
