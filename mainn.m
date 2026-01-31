% ========================================================================
% Monte Carlo Simulation – UAV-assisted Hybrid RIS
% Distance-aware Near-field / Far-field Channel Model
% Beta computed as mixture average per Eq.(19):
%   beta = P_LoS*beta_LoS + (1-P_LoS)*beta_NLoS
% with beta_X per Eq.(20): K0*d^{-eps_X}*10^{-xi_X/10}
% ========================================================================

clc; clear; close all;
rng(1);

%% ================= SYSTEM PARAMETERS =================
K  = 4; Nt = 8; Nu = 2;
N  = 32; Nx = 8; Ny = N/Nx;
Na_vec = [0 2 4 8 16 32];

T = 20; N_MC = 100;

Pmax_uav = 20;
sigma2_u = 1e-9;
sigma2_r = 1e-10;
amax = 10;
lambda = 0.1;

% Path loss constant
K0 = 1e-3;

% Path-loss exponents (base)
eps0 = 3.2; eps1 = 2.2; eps2 = 2.0;
eps0_LoS = eps0; eps0_NLoS = eps0; % UAV–UE 
eps1_LoS = eps1; eps1_NLoS = eps1; % UAV–RIS
 eps2_LoS = eps2; eps2_NLoS = eps2; % RIS–UE


% Rician factors
kappa0 = 0;
kappa1 = 1e10;
kappa2 = 10;

% LoS probability parameters (Eq.18)
a_los = 9.61; b_los = 0.16;

% Shadowing (dB std) for Eq.(20)
sigma_LoS  = 1;
sigma_NLoS = 8;

%% ================= TOPOLOGY =================
r_RIS = [0 0 30];
z_ue  = 1.65;
area  = 200;

v_init  = [-60 -60 80];
v_final = [ 60  60 80];

v_traj = zeros(T,3);
for t=1:T
    a = (t-1)/(T-1);
    v_traj(t,:) = (1-a)*v_init + a*v_final;
end

%% ================= RAYLEIGH DISTANCE =================
D_RIS = (max(Nx,Ny)-1)*lambda/2;
dR = 2*D_RIS^2/lambda;

%% ================= STORAGE =================
SumRate = zeros(N_MC,length(Na_vec));

%% ================= MONTE CARLO =================
for mc = 1:N_MC

    UE_pos = [(2*area)*(rand(K,1)-0.5), ...
              (2*area)*(rand(K,1)-0.5), ...
               z_ue*ones(K,1)];

    for na_idx = 1:length(Na_vec)
        Na = Na_vec(na_idx);
        Rate = zeros(K,T);

        for t = 1:T
            v_t = v_traj(t,:);

            %% ========= UAV–RIS CHANNEL (distance-aware) =========
            d1 = norm(v_t-r_RIS);

            % === beta1 by Eq.(19) mixture average
            beta1 = beta_mix_eq19(v_t, r_RIS, K0, ...
                eps1_LoS, eps1_NLoS, sigma_LoS, sigma_NLoS, a_los, b_los);

            H1 = zeros(N,Nt);

            if d1 < dR
                % -------- Near-field --------
                for n=1:N
                    nx = mod(n-1,Nx); ny = floor((n-1)/Nx);
                    r_n = r_RIS + [nx*lambda/2, ny*lambda/2, 0];
                    for m=1:Nt
                        r_m = v_t + [(m-1)*lambda/2,0,0];
                        rnm = norm(r_n-r_m);
                        H1(n,m) = exp(-1j*2*pi*rnm/lambda)/rnm;
                    end
                end
             
            else
                % -------- Far-field (Rician using LoS_channel) --------
                H_LoS = LoS_channel(Nt, N, 'UAV-RIS');
                G1 = sqrt(kappa1/(kappa1+1))*H_LoS + ...
                     sqrt(1/(kappa1+1))*(randn(N,Nt)+1j*randn(N,Nt))/sqrt(2);
                H1 = sqrt(beta1)*G1;
            end

            %% ========= RIS COEFFICIENTS =========
            alpha = zeros(N,1);
            for n=1:N
                if n<=Na
                    amp = 1+(amax-1)*rand;
                else
                    amp = 1;
                end
                alpha(n)=amp*exp(1j*2*pi*rand);
            end
            Upsilon = diag(alpha);
            Psi = diag([alpha(1:Na); zeros(N-Na,1)]);

            %% ========= USERS =========
            for k=1:K
                pos = UE_pos(k,:);

                % UAV–UE (Rayleigh)
                d0 = norm(v_t-pos);

                % === beta0 by Eq.(19) mixture average
                beta0 = beta_mix_eq19(v_t, pos, K0, ...
                    eps0_LoS, eps0_NLoS, sigma_LoS, sigma_NLoS, a_los, b_los);
                if kappa0 == 0
                 % Rayleigh fading: G0 = 1/sqrt(2) (X + iY)
                  G0 = (randn(Nu,Nt) + 1j*randn(Nu,Nt)) / sqrt(2);
                else
                 % Rician fading:
                 % G0 = sqrt(kappa0/(kappa0+1))*1 + sqrt(1/(kappa0+1))*1/sqrt(2)*(X+iY)
                  % thành phần LoS đúng như hình (hằng số)
                 G0_NLoS = (randn(Nu,Nt) + 1j*randn(Nu,Nt)) / sqrt(2);
                 G0 = sqrt(kappa0/(kappa0+1)) + sqrt(1/(kappa0+1))*G0_NLoS;
                end
                H0 = sqrt(beta0) * G0;

                


                                % RIS–UE (distan-aware)
                d2 = norm(r_RIS-pos);

                % === beta2 by Eq.(19) mixture average
                beta2 = beta_mix_eq19(r_RIS, pos, K0, ...
                    eps2_LoS, eps2_NLoS, sigma_LoS, sigma_NLoS, a_los, b_los);

                H2 = zeros(Nu,N);

                if d2 < dR
                    % -------- Near-field --------
                    for n=1:N
                        nx=mod(n-1,Nx); ny=floor((n-1)/Nx);
                        r_n=r_RIS+[nx*lambda/2,ny*lambda/2,0];
                        for u_=1:Nu
                            r_u=pos+[(u_-1)*lambda/2,0,0];
                            rnu=norm(r_n-r_u);
                            H2(u_,n)=exp(-1j*2*pi*rnu/lambda)/rnu;
                        end
                    end
                    H2 = sqrt(beta2) * H2;
                else
                    % -------- Far-field (Rician using LoS_channel) --------
                    H_LoS2 = LoS_channel(N, Nu, 'RIS-UE');
                    G1 = sqrt(kappa2/(kappa2+1))*H_LoS2 + ...
                            sqrt(1/(kappa2+1))*(randn(Nu,N)+1j*randn(Nu,N))/sqrt(2);
                    H2 = sqrt(beta2)*G1;
                end

                %% ========= EFFECTIVE CHANNEL =========
                Heff = H0 + H2*Upsilon*H1;

                [U,S,V] = svd(Heff,'econ');
                w = sqrt(Pmax_uav)*V(:,1)/norm(V(:,1));
                u = U(:,1);

                S_pow = abs(u'*Heff*w)^2;
                N_ris = sigma2_r*norm(u'*H2*Psi)^2;

                Rate(k,t)=log2(1+S_pow/(N_ris+sigma2_u));
            end
        end

        SumRate(mc,na_idx) = min(mean(Rate,2));
    end
end

%% ================= RESULTS =================
AvgSum = mean(SumRate,1);
figure; plot(Na_vec,AvgSum,'-o','LineWidth',2);
grid on; xlabel('N_a'); ylabel('Min Average User Rate (bps/Hz)');
title('Hybrid RIS - Min Average User Rate (Eq.19 mixture-average \beta)');

%% ================= HELPER FUNCTIONS =================

function H = LoS_channel(Nt, Nr, channel)
    Nx = 8;
    H = zeros(Nr,Nt);

    % independent random angles
    r1 = rand; r2 = rand; r3 = rand;

    if strcmp(channel, 'RIS-UE')
        AoD    = 2*pi * r1;
        AoA_az = 2*pi * r2;                 
        AoA_el = 2*pi * r3;

        a_rx = exp(1i * (0:Nr-1) .* pi .* sin(AoD)).';

        sinsin = sin(AoA_az)*sin(AoA_el);
        sincos = sin(AoA_az)*cos(AoA_el);
        n = 0:Nt-1;
        a_tx = exp(1i * pi * ( floor(n./Nx).*sinsin + (n-floor(n./Nx)*Nx) * sincos )).';
        H = a_rx*a_tx';

    elseif strcmp(channel, 'UAV-RIS')
        AoD = 2*pi * r1;
        a_tx = exp(1i * (0:Nt-1) .* pi .* sin(AoD)).';

        AoA_az = 2*pi * r2;
        AoA_el = pi*r3 - pi/2;
        sinsin = sin(AoA_az)*sin(AoA_el);
        sincos = sin(AoA_az)*cos(AoA_el);
        n = 0:Nr-1;
        a_rx = exp(1i * pi * ( floor(n./Nx).*sinsin + (n-floor(n./Nx)*Nx) * sincos )).';

        H = a_rx*a_tx';

    
    end
end

function beta = beta_mix_eq19(p_i, p_j, K0, eps_LoS, eps_NLoS, sigma_LoS, sigma_NLoS, a_env, b_env)
% Implements Eq.(18)-(20) but returns Eq.(19) mixture-average beta:
%   beta = P_LoS*beta_LoS + (1-P_LoS)*beta_NLoS
% where beta_X = K0*d^{-eps_X}*10^{-xi_X/10}, xi_X ~ N(0,sigma_X^2)

    d   = norm(p_i - p_j);
    d2d = norm(p_i(1:2) - p_j(1:2));
    h   = abs(p_i(3) - p_j(3));

    theta = atan2d(h, max(d2d, 1e-9)); % elevation angle in degrees

    % Eq.(18)
    P_LoS = 1 ./ (1 + a_env * exp(-b_env * (theta - a_env)));

    % Eq.(20): independent shadowing for LoS and NLoS terms
    xi_L = sigma_LoS  * randn();
    xi_N = sigma_NLoS * randn();

    beta_L = K0 * d^(-eps_LoS)  * 10^(-xi_L/10);
    beta_N = K0 * d^(-eps_NLoS) * 10^(-xi_N/10);

    % Eq.(19): mixture average
    beta = P_LoS * beta_L + (1 - P_LoS) * beta_N;
end
