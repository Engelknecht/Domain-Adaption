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