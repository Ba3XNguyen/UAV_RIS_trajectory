% ========================================================================
% Compare GA vs DE vs PSO - Impact of Hybrid RIS (Na sweep)
% 100 iterations per Na value, Na_vec = [0 2 4 8 16 32]
% ========================================================================
clc; clear; close all;
rng(1);

%% ================= SYSTEM PARAMETERS =================
K  = 4; Nt = 8; Nu = 2;
N  = 32; Nx = 8; Ny = N/Nx;
T = 20;

Pmax_uav = 20;
sigma2_u = 1e-9;
sigma2_r = 1e-10;
amax = 10;
lambda = 0.1;

K0 = 1e-3;
eps0 = 3.2; eps1 = 2.2; eps2 = 2.0;
eps0_LoS = eps0; eps0_NLoS = eps0;
eps1_LoS = eps1; eps1_NLoS = eps1;
eps2_LoS = eps2; eps2_NLoS = eps2;

kappa0 = 0;
kappa1 = 1e10;
kappa2 = 10;

a_los = 9.61; b_los = 0.16;
sigma_LoS  = 1;
sigma_NLoS = 8;

z_ue  = 1.65;
area  = 200;

% Load UE positions or create once for fair comparison
if exist('UE_positions.mat', 'file')
    load('UE_positions.mat', 'UE_pos');
else
    UE_pos = [(2*area)*(rand(K,1)-0.5), ...
              (2*area)*(rand(K,1)-0.5), ...
               z_ue*ones(K,1)];
    save('UE_positions.mat', 'UE_pos');
end

% Rayleigh distance
D_RIS = (max(Nx,Ny)-1)*lambda/2;
dR = 2*D_RIS^2/lambda;

%% ================= COMMON SETTINGS =================
max_iter = 200;      % Tăng lên để hội tụ tốt hơn
pop_size = 100;      % Tăng kích thước quần thể
NP = 100;
SwarmSize = 100;
Na_vec = [0 2 4 8 16 32];
n_monte = 3;         % Số lần chạy Monte Carlo cho mỗi Na

RIS_bounds = [-100 100; -100 100; 20 50];
UAV_bounds = [-100 100; -100 100; 60 100];
amp_bounds = [1 amax];

%% ================= RUN GA =================
fprintf('Running GA with Na sweep (%d iters per Na, %d Monte Carlo runs)...\n', max_iter, n_monte);
rng(10);
[GA_Best_Rate_vs_Na] = run_ga_sweep(pop_size, max_iter, Na_vec, n_monte, RIS_bounds, UAV_bounds, amp_bounds, ...
    UE_pos, K, Nt, Nu, N, Nx, Ny, T, Pmax_uav, sigma2_u, sigma2_r, amax, lambda, ...
    K0, eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);

%% ================= RUN DE =================
fprintf('Running DE with Na sweep (%d iters per Na, %d Monte Carlo runs)...\n', max_iter, n_monte);
rng(20);
[DE_Best_Rate_vs_Na] = run_de_sweep(NP, max_iter, Na_vec, n_monte, RIS_bounds, UAV_bounds, amp_bounds, ...
    UE_pos, K, Nt, Nu, N, Nx, Ny, T, Pmax_uav, sigma2_u, sigma2_r, amax, lambda, ...
    K0, eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);

%% ================= RUN PSO =================
fprintf('Running PSO with Na sweep (%d iters per Na, %d Monte Carlo runs)...\n', max_iter, n_monte);
rng(30);
[PSO_Best_Rate_vs_Na] = run_pso_sweep(SwarmSize, max_iter, Na_vec, n_monte, RIS_bounds, UAV_bounds, amp_bounds, ...
    UE_pos, K, Nt, Nu, N, Nx, Ny, T, Pmax_uav, sigma2_u, sigma2_r, amax, lambda, ...
    K0, eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);

%% ================= PLOT COMPARISON =================
figure('Position', [100 100 900 500]);
plot(Na_vec, GA_Best_Rate_vs_Na, 'r-o', 'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'r'); hold on;
plot(Na_vec, DE_Best_Rate_vs_Na, 'b-s', 'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'b');
plot(Na_vec, PSO_Best_Rate_vs_Na, 'm-^', 'LineWidth', 2.5, 'MarkerSize', 8, 'MarkerFaceColor', 'm');
grid on; xlabel('N_a (Active Elements)'); ylabel('Min User Rate (bps/Hz)');
title(sprintf('Impact of Hybrid RIS - Algorithm Comparison (%d iter, %d MC)', max_iter, n_monte));
legend('GA','DE','PSO','Location','southeast');
set(gca, 'FontSize', 12);

fprintf('\nFinal Results (averaged over %d Monte Carlo runs):\n', n_monte);
fprintf('Na\tGA\tDE\tPSO\n');
for i=1:length(Na_vec)
    fprintf('%d\t%.4f\t%.4f\t%.4f\n', Na_vec(i), GA_Best_Rate_vs_Na(i), DE_Best_Rate_vs_Na(i), PSO_Best_Rate_vs_Na(i));
end

save('compare_impact_Na.mat','Na_vec','GA_Best_Rate_vs_Na','DE_Best_Rate_vs_Na','PSO_Best_Rate_vs_Na');
fprintf('\nResults saved to compare_impact_Na.mat\n');

%% ================= GA SWEEP =================
function Best_Rate_vs_Na = run_ga_sweep(pop_size, max_gen, Na_vec, n_monte, RIS_bounds, UAV_bounds, amp_bounds, ...
    UE_pos, K, Nt, Nu, N, Nx, Ny, T, Pmax_uav, sigma2_u, sigma2_r, amax, lambda, ...
    K0, eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR)

    pc = 0.8; pm = 0.05; elite_ratio = 0.2;
    Best_Rate_vs_Na = zeros(length(Na_vec),1);

    for na_idx = 1:length(Na_vec)
        Na = Na_vec(na_idx);
        fprintf('  GA: Na=%d ', Na);
        
        monte_results = zeros(n_monte,1);
        
        for mc = 1:n_monte
            chrom_len = 3 + 3*T + Na + N;

            population = zeros(pop_size, chrom_len);
            for i = 1:pop_size
                population(i,1) = RIS_bounds(1,1) + (RIS_bounds(1,2)-RIS_bounds(1,1))*rand;
                population(i,2) = RIS_bounds(2,1) + (RIS_bounds(2,2)-RIS_bounds(2,1))*rand;
                population(i,3) = RIS_bounds(3,1) + (RIS_bounds(3,2)-RIS_bounds(3,1))*rand;
                idx = 4;
                for t = 1:T
                    population(i,idx)   = UAV_bounds(1,1) + (UAV_bounds(1,2)-UAV_bounds(1,1))*rand;
                    population(i,idx+T) = UAV_bounds(2,1) + (UAV_bounds(2,2)-UAV_bounds(2,1))*rand;
                    population(i,idx+2*T) = UAV_bounds(3,1) + (UAV_bounds(3,2)-UAV_bounds(3,1))*rand;
                    idx = idx + 1;
                end
                idx = 4 + 3*T;
                if Na > 0
                    population(i,idx:idx+Na-1) = amp_bounds(1) + (amp_bounds(2)-amp_bounds(1))*rand(1,Na);
                end
                idx = 4 + 3*T + Na;
                population(i,idx:idx+N-1) = 2*pi*rand(1,N);
            end

            best_ever = -inf;

            for gen = 1:max_gen
                fitness = zeros(pop_size,1);
                parfor i = 1:pop_size
                    fitness(i) = evaluate_fitness(population(i,:), UE_pos, K, Nt, Nu, N, Nx, Ny, Na, T, ...
                        Pmax_uav, sigma2_u, sigma2_r, amax, lambda, K0, ...
                        eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
                        kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);
                end
                best_fit = max(fitness);
                if best_fit > best_ever
                    best_ever = best_fit;
                end

                n_elite = round(elite_ratio * pop_size);
                [~, sorted_idx] = sort(fitness, 'descend');
                new_population = zeros(pop_size, chrom_len);
                new_population(1:n_elite,:) = population(sorted_idx(1:n_elite),:);

                for i = n_elite+1:pop_size
                    idx1 = randi(pop_size); idx2 = randi(pop_size);
                    if fitness(idx1) > fitness(idx2)
                        new_population(i,:) = population(idx1,:);
                    else
                        new_population(i,:) = population(idx2,:);
                    end
                end

                for i = n_elite+1:2:pop_size-1
                    if rand < pc
                        point = randi(chrom_len-1);
                        temp = new_population(i, point+1:end);
                        new_population(i, point+1:end) = new_population(i+1, point+1:end);
                        new_population(i+1, point+1:end) = temp;
                    end
                end

                for i = n_elite+1:pop_size
                    for j = 1:chrom_len
                        if rand < pm
                            if j <= 3
                                dim = j;
                                new_population(i,j) = RIS_bounds(dim,1) + (RIS_bounds(dim,2)-RIS_bounds(dim,1))*rand;
                            elseif j <= 3 + 3*T
                                pos_idx = j - 3;
                                if pos_idx <= T, dim = 1; elseif pos_idx <= 2*T, dim = 2; else, dim = 3; end
                                new_population(i,j) = UAV_bounds(dim,1) + (UAV_bounds(dim,2)-UAV_bounds(dim,1))*rand;
                            elseif j <= 3 + 3*T + Na
                                new_population(i,j) = amp_bounds(1) + (amp_bounds(2)-amp_bounds(1))*rand;
                            else
                                new_population(i,j) = 2*pi*rand;
                            end
                        end
                    end
                end

                population = new_population;
            end
            
            monte_results(mc) = best_ever;
            fprintf('.');
        end
        
        Best_Rate_vs_Na(na_idx) = mean(monte_results);
        fprintf(' avg=%.4f\n', Best_Rate_vs_Na(na_idx));
    end
end

%% ================= DE SWEEP =================
function Best_Rate_vs_Na = run_de_sweep(NP, max_iter, Na_vec, n_monte, RIS_bounds, UAV_bounds, amp_bounds, ...
    UE_pos, K, Nt, Nu, N, Nx, Ny, T, Pmax_uav, sigma2_u, sigma2_r, amax, lambda, ...
    K0, eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR)

    F = 0.5; CR = 0.95;
    Best_Rate_vs_Na = zeros(length(Na_vec),1);

    for na_idx = 1:length(Na_vec)
        Na = Na_vec(na_idx);
        fprintf('  DE: Na=%d ', Na);
        
        monte_results = zeros(n_monte,1);
        
        for mc = 1:n_monte
            D = 3 + 3*T + Na + N;
            lb = zeros(1,D); ub = zeros(1,D);
            lb(1:3) = [RIS_bounds(1,1), RIS_bounds(2,1), RIS_bounds(3,1)];
            ub(1:3) = [RIS_bounds(1,2), RIS_bounds(2,2), RIS_bounds(3,2)];
            idx = 4;
            lb(idx:idx+T-1) = UAV_bounds(1,1); ub(idx:idx+T-1) = UAV_bounds(1,2);
            lb(idx+T:idx+2*T-1) = UAV_bounds(2,1); ub(idx+T:idx+2*T-1) = UAV_bounds(2,2);
            lb(idx+2*T:idx+3*T-1) = UAV_bounds(3,1); ub(idx+2*T:idx+3*T-1) = UAV_bounds(3,2);
            idx = 4 + 3*T;
            if Na > 0
                lb(idx:idx+Na-1) = amp_bounds(1); ub(idx:idx+Na-1) = amp_bounds(2);
            end
            idx = 4 + 3*T + Na;
            lb(idx:idx+N-1) = 0; ub(idx:idx+N-1) = 2*pi;

            population = repmat(lb,NP,1) + rand(NP,D).*repmat((ub-lb),NP,1);
            fitness = zeros(NP,1);
            parfor i = 1:NP
                fitness(i) = evaluate_fitness(population(i,:), UE_pos, K, Nt, Nu, N, Nx, Ny, Na, T, ...
                    Pmax_uav, sigma2_u, sigma2_r, amax, lambda, K0, ...
                    eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
                    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);
            end

            best_ever = -inf;

            for iter = 1:max_iter
                trial_population = zeros(NP,D);
                for i = 1:NP
                    candidates = setdiff(1:NP, i);
                    r_idx = randperm(length(candidates), 3);
                    r1 = candidates(r_idx(1)); r2 = candidates(r_idx(2)); r3 = candidates(r_idx(3));
                    mutant = population(r1,:) + F * (population(r2,:) - population(r3,:));
                    mutant = max(mutant, lb); mutant = min(mutant, ub);
                    trial = population(i,:);
                    j_rand = randi(D);
                    for j = 1:D
                        if rand < CR || j == j_rand
                            trial(j) = mutant(j);
                        end
                    end
                    trial_population(i,:) = trial;
                end

                trial_fitness = zeros(NP,1);
                parfor i = 1:NP
                    trial_fitness(i) = evaluate_fitness(trial_population(i,:), UE_pos, K, Nt, Nu, N, Nx, Ny, Na, T, ...
                        Pmax_uav, sigma2_u, sigma2_r, amax, lambda, K0, ...
                        eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
                        kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);
                end

                for i = 1:NP
                    if trial_fitness(i) > fitness(i)
                        population(i,:) = trial_population(i,:);
                        fitness(i) = trial_fitness(i);
                    end
                end

                best_fit = max(fitness);
                if best_fit > best_ever
                    best_ever = best_fit;
                end
            end
            
            monte_results(mc) = best_ever;
            fprintf('.');
        end
        
        Best_Rate_vs_Na(na_idx) = mean(monte_results);
        fprintf(' avg=%.4f\n', Best_Rate_vs_Na(na_idx));
    end
end

%% ================= PSO SWEEP =================
function Best_Rate_vs_Na = run_pso_sweep(SwarmSize, MaxIter, Na_vec, n_monte, RIS_bounds, UAV_bounds, amp_bounds, ...
    UE_pos, K, Nt, Nu, N, Nx, Ny, T, Pmax_uav, sigma2_u, sigma2_r, amax, lambda, ...
    K0, eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR)

    w = 0.7; c1 = 1.7; c2 = 1.7;
    Best_Rate_vs_Na = zeros(length(Na_vec),1);

    for na_idx = 1:length(Na_vec)
        Na = Na_vec(na_idx);
        fprintf('  PSO: Na=%d ', Na);
        
        monte_results = zeros(n_monte,1);
        
        for mc = 1:n_monte
            D = 3 + 3*T + Na + N;
            lb = zeros(1,D); ub = zeros(1,D);
            lb(1:3) = [RIS_bounds(1,1), RIS_bounds(2,1), RIS_bounds(3,1)];
            ub(1:3) = [RIS_bounds(1,2), RIS_bounds(2,2), RIS_bounds(3,2)];
            idx = 4;
            lb(idx:idx+T-1) = UAV_bounds(1,1); ub(idx:idx+T-1) = UAV_bounds(1,2);
            lb(idx+T:idx+2*T-1) = UAV_bounds(2,1); ub(idx+T:idx+2*T-1) = UAV_bounds(2,2);
            lb(idx+2*T:idx+3*T-1) = UAV_bounds(3,1); ub(idx+2*T:idx+3*T-1) = UAV_bounds(3,2);
            idx = 4 + 3*T;
            if Na > 0
                lb(idx:idx+Na-1) = amp_bounds(1); ub(idx:idx+Na-1) = amp_bounds(2);
            end
            idx = 4 + 3*T + Na;
            lb(idx:idx+N-1) = 0; ub(idx:idx+N-1) = 2*pi;

            X = repmat(lb, SwarmSize, 1) + rand(SwarmSize, D) .* repmat((ub-lb), SwarmSize, 1);
            V = zeros(SwarmSize, D);

            pBest = X;
            pBestFit = zeros(SwarmSize,1);
            parfor i = 1:SwarmSize
                pBestFit(i) = evaluate_fitness(X(i,:), UE_pos, K, Nt, Nu, N, Nx, Ny, Na, T, ...
                    Pmax_uav, sigma2_u, sigma2_r, amax, lambda, K0, ...
                    eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
                    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);
            end

            gBestFit = max(pBestFit); gBest = pBest(pBestFit==gBestFit, :);
            gBest = gBest(1,:);

            for iter = 1:MaxIter
                r1 = rand(SwarmSize, D); r2 = rand(SwarmSize, D);
                V = w*V + c1*r1.*(pBest - X) + c2*r2.*(repmat(gBest, SwarmSize, 1) - X);
                X = X + V;
                X = max(X, repmat(lb, SwarmSize, 1));
                X = min(X, repmat(ub, SwarmSize, 1));

                fit = zeros(SwarmSize,1);
                parfor i = 1:SwarmSize
                    fit(i) = evaluate_fitness(X(i,:), UE_pos, K, Nt, Nu, N, Nx, Ny, Na, T, ...
                        Pmax_uav, sigma2_u, sigma2_r, amax, lambda, K0, ...
                        eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
                        kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR);
                end

                improved = fit > pBestFit;
                pBestFit(improved) = fit(improved);
                pBest(improved,:) = X(improved,:);

                [iterBest, iterIdx] = max(pBestFit);
                if iterBest > gBestFit
                    gBestFit = iterBest;
                    gBest = pBest(iterIdx,:);
                end
            end
            
            monte_results(mc) = gBestFit;
            fprintf('.');
        end
        
        Best_Rate_vs_Na(na_idx) = mean(monte_results);
        fprintf(' avg=%.4f\n', Best_Rate_vs_Na(na_idx));
    end
end

%% ================= FITNESS + HELPERS =================
function fitness = evaluate_fitness(chromosome, UE_pos, K, Nt, Nu, N, Nx, Ny, Na, T, ...
    Pmax_uav, sigma2_u, sigma2_r, amax, lambda, K0, ...
    eps0_LoS, eps0_NLoS, eps1_LoS, eps1_NLoS, eps2_LoS, eps2_NLoS, ...
    kappa0, kappa1, kappa2, a_los, b_los, sigma_LoS, sigma_NLoS, dR)

    old_seed = rng;
    rng(42);

    r_RIS = chromosome(1:3);
    v_traj = zeros(T,3);
    idx = 4;
    v_traj(:,1) = chromosome(idx:idx+T-1)';
    v_traj(:,2) = chromosome(idx+T:idx+2*T-1)';
    v_traj(:,3) = chromosome(idx+2*T:idx+3*T-1)';

    idx = 4 + 3*T;
    if Na > 0
        amp_active = chromosome(idx:idx+Na-1);
        phase_all = chromosome(idx+Na:idx+Na+N-1);
    else
        amp_active = [];
        phase_all = chromosome(idx:idx+N-1);
    end

    alpha = zeros(N,1);
    for n = 1:N
        if n <= Na
            alpha(n) = amp_active(n) * exp(1j*phase_all(n));
        else
            alpha(n) = 1 * exp(1j*phase_all(n));
        end
    end
    Upsilon = diag(alpha);
    Psi = diag([alpha(1:Na); zeros(N-Na,1)]);

    Rate = zeros(K,T);
    for t = 1:T
        v_t = v_traj(t,:);
        d1 = norm(v_t - r_RIS);
        beta1 = beta_mix_eq19(v_t, r_RIS, K0, eps1_LoS, eps1_NLoS, sigma_LoS, sigma_NLoS, a_los, b_los);
        H1 = zeros(N,Nt);
        if d1 < dR
            for n = 1:N
                nx = mod(n-1,Nx); ny = floor((n-1)/Nx);
                r_n = r_RIS + [nx*lambda/2, ny*lambda/2, 0];
                for m = 1:Nt
                    r_m = v_t + [(m-1)*lambda/2, 0, 0];
                    rnm = norm(r_n - r_m);
                    H1(n,m) = exp(-1j*2*pi*rnm/lambda) / rnm;
                end
            end
        else
            H_LoS = LoS_channel(Nt, N, 'UAV-RIS');
            G1 = sqrt(kappa1/(kappa1+1))*H_LoS + sqrt(1/(kappa1+1))*(randn(N,Nt)+1j*randn(N,Nt))/sqrt(2);
            H1 = sqrt(beta1)*G1;
        end

        for k = 1:K
            pos = UE_pos(k,:);
            beta0 = beta_mix_eq19(v_t, pos, K0, eps0_LoS, eps0_NLoS, sigma_LoS, sigma_NLoS, a_los, b_los);
            if kappa0 == 0
                G0 = (randn(Nu,Nt) + 1j*randn(Nu,Nt)) / sqrt(2);
            else
                G0_NLoS = (randn(Nu,Nt) + 1j*randn(Nu,Nt)) / sqrt(2);
                G0 = sqrt(kappa0/(kappa0+1)) + sqrt(1/(kappa0+1))*G0_NLoS;
            end
            H0 = sqrt(beta0) * G0;

            d2 = norm(r_RIS - pos);
            beta2 = beta_mix_eq19(r_RIS, pos, K0, eps2_LoS, eps2_NLoS, sigma_LoS, sigma_NLoS, a_los, b_los);
            H2 = zeros(Nu,N);
            if d2 < dR
                for n = 1:N
                    nx = mod(n-1,Nx); ny = floor((n-1)/Nx);
                    r_n = r_RIS + [nx*lambda/2, ny*lambda/2, 0];
                    for u_ = 1:Nu
                        r_u = pos + [(u_-1)*lambda/2, 0, 0];
                        rnu = norm(r_n - r_u);
                        H2(u_,n) = exp(-1j*2*pi*rnu/lambda) / rnu;
                    end
                end
                H2 = sqrt(beta2) * H2;
            else
                H_LoS2 = LoS_channel(N, Nu, 'RIS-UE');
                G1 = sqrt(kappa2/(kappa2+1))*H_LoS2 + sqrt(1/(kappa2+1))*(randn(Nu,N)+1j*randn(Nu,N))/sqrt(2);
                H2 = sqrt(beta2)*G1;
            end

            Heff = H0 + H2*Upsilon*H1;
            [U,~,V] = svd(Heff,'econ');
            w = sqrt(Pmax_uav)*V(:,1)/norm(V(:,1));
            u = U(:,1);
            S_pow = abs(u'*Heff*w)^2;
            N_ris = sigma2_r*norm(u'*H2*Psi)^2;
            Rate(k,t) = log2(1 + S_pow/(N_ris + sigma2_u));
        end
    end

    fitness = min(mean(Rate, 2));
    if fitness < 0 || isnan(fitness) || isinf(fitness)
        fitness = 0;
    end

    rng(old_seed);
end

function H = LoS_channel(Nt, Nr, channel)
    Nx = 8; H = zeros(Nr,Nt);
    r1 = rand; r2 = rand; r3 = rand;
    if strcmp(channel, 'RIS-UE')
        AoD = 2*pi * r1; AoA_az = 2*pi * r2; AoA_el = 2*pi * r3;
        a_rx = exp(1i * (0:Nr-1) .* pi .* sin(AoD)).';
        sinsin = sin(AoA_az)*sin(AoA_el);
        sincos = sin(AoA_az)*cos(AoA_el);
        n = 0:Nt-1;
        a_tx = exp(1i * pi * ( floor(n./Nx).*sinsin + (n-floor(n./Nx)*Nx) * sincos )).';
        H = a_rx*a_tx';
    elseif strcmp(channel, 'UAV-RIS')
        AoD = 2*pi * r1;
        a_tx = exp(1i * (0:Nt-1) .* pi .* sin(AoD)).';
        AoA_az = 2*pi * r2; AoA_el = pi*r3 - pi/2;
        sinsin = sin(AoA_az)*sin(AoA_el);
        sincos = sin(AoA_az)*cos(AoA_el);
        n = 0:Nr-1;
        a_rx = exp(1i * pi * ( floor(n./Nx).*sinsin + (n-floor(n./Nx)*Nx) * sincos )).';
        H = a_rx*a_tx';
    end
end

function beta = beta_mix_eq19(p_i, p_j, K0, eps_LoS, eps_NLoS, sigma_LoS, sigma_NLoS, a_env, b_env)
    d = norm(p_i - p_j);
    d2d = norm(p_i(1:2) - p_j(1:2));
    h = abs(p_i(3) - p_j(3));
    theta = atan2d(h, max(d2d, 1e-9));
    P_LoS = 1 ./ (1 + a_env * exp(-b_env * (theta - a_env)));
    xi_L = sigma_LoS  * randn();
    xi_N = sigma_NLoS * randn();
    beta_L = K0 * d^(-eps_LoS)  * 10^(-xi_L/10);
    beta_N = K0 * d^(-eps_NLoS) * 10^(-xi_N/10);
    beta = P_LoS * beta_L + (1 - P_LoS) * beta_N;
end
