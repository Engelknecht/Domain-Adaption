clear; clc;

%% Messreihenfolge
masses = [10,25,50,10,25,50,10,15,20,25,50,5,0,0,10,15,20,25,50,5,10,25,50]';
%Referenze Healthy
ref    = [0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,0,0,0,0,0,0]';

%% Daten laden
D = load('C:\Users\malte\source\repos\IP Domain adaption\IdentData_240s.mat');

mfFreq     = D.mfFreq;      % 23x4 double 
mfFreqStds = D.mfFreqStds;  % 23x4 double
mfInfo = D.mfInfo;          % 23x2 double
mfModes = D.mfModes;        % 23x16 double

%% künstliches Aufblähen
n = 300;
rng(0);

%% Extraktion der Daten
Healthy = (masses == 0) & (ref == 0);
Xt_H_mean = mfFreq(Healthy,:);
Xt_H_std  = mfFreqStds(Healthy,:);

Damage = (masses == 50) & (ref == 0);
Xt_D_mean = mfFreq(Damage,:);
Xt_D_std  = mfFreqStds(Damage,:);

%NAN rausfiltern
Xt_D_std(~isfinite(Xt_D_std)) = 0;   % keine künstliche Streuung an diesen Stellen
Xt_D_std(Xt_D_std < 0) = 0;          % optional: falls negative std vorkommen

%% Healthy: keine Masse, Referenz

[rowsH, colsH] = size(Xt_H_mean);
epsH = randn(n, rowsH, colsH);  % (n x rowsH x 4)
muH  = reshape(Xt_H_mean, 1, rowsH, colsH);
sigH = reshape(Xt_H_std , 1, rowsH, colsH);
X_H_samples = muH + epsH .* sigH;   % (n x rowsH x 4)
rows = size(Xt_H_mean, 1); % erst aus Xt_H_mean Spalten extrahieren
X_H_target = reshape(X_H_samples, n*rows, 4); % 300x4 double
yt = zeros(n,1); %numel(yt) = 1800

%% Damage
[rowsD, colsD] = size(Xt_D_mean);
epsD = randn(n, rowsD, colsD);   % (n x rowsD x 4)
muD  = reshape(Xt_D_mean, 1, rowsD, colsD);
sigD = reshape(Xt_D_std , 1, rowsD, colsD);
X_D_samples = muD + epsD .* sigD;    % (n x rowsD x 4)
rows = size(Xt_D_mean, 1); % erst aus Xt_H_mean Spalten extrahieren
X_D_target = reshape(X_D_samples, n*rows, 4); % 300x4 double
%ys = zeros(n,1);

%% All
X_target = [X_H_target; X_D_target];
yt = [zeros(n,1); repmat([2;1;5;4;3], n, 1)]; % Länge = n + 5n = 6n = 1800

%% Get ids for healthy/damage state of source and target domain
% Schritt 1 Alg 1
iHealthy_source = (ref == 0);
iDamage_source  = (ref == 1);

iHealthy_target = (yt == 0);
iDamage_target  = (yt == 1);

Xs = mfFreq(ref == 1, :); % Frequenz Source als Ref

% %kernel strukturieren
% Kss = ref * ref.';   
% Kst = ref * yt.';   
% Kts = yt * ref.';   
% Ktt = yt * yt.';  
% 
% K = [Kss, Kst;
%      Kts, Ktt];    % alles 0?



%% TCA Parameter
%kernel strukturieren

kern = [];                  % kein Kernel ?
hyp  = [];                  % keine Hyperparameter ?
mu   = 1e-2;                % Genauigkeit
k    = min(10,size(Xs,2));  % Anzahl Eigenvektoren (d = 4) // plot 2D => k = 2

[Zs, Zt, W, mmd] = tca(Xs, X_target, kern, hyp, mu, k);

%% Ausgabe-Block
results = struct();

results.ns  = size(Xs,1);
results.nt  = size(X_target,1);
results.d   = size(Xs,2);
results.k   = k;

results.mmd = mmd;
results.W   = W;

results.Zs  = Zs;
results.Zt  = Zt;

results.iHealthy_target = iHealthy_target;
results.iDamage_target  = iDamage_target;

%% Konsolenausgabe
fprintf('--- TCA Ergebnisse ---\n');
fprintf('Source Samples: %d\n', results.ns);
fprintf('Target Samples: %d\n', results.nt);
fprintf('Feature-Dimension: %d\n', results.d);
fprintf('Embedding-Dimension k: %d\n', results.k);
fprintf('MMD nach TCA: %.4e\n', results.mmd);

%% Optional: Visualisierung (erste 2 Komponenten)
figure; hold on; grid on;
scatter(Zt(iHealthy_target,1), Zt(iHealthy_target,2), 15, 'b', 'filled');
scatter(Zt(iDamage_target,1),  Zt(iDamage_target,2),  15, 'r', 'filled');
legend('Healthy Target','Damage Target');
xlabel('TC 1'); ylabel('TC 2');
title('Target Domain nach TCA');