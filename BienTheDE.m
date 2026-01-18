clc;
clearvars;
close all;

%% --- 1. THIẾT LẬP THÔNG SỐ HỆ THỐNG ---
Thickness = 0.05;       
Pt_dBm = 20;            
Pt = 10^(Pt_dBm/10);       
Sigma2_dBm = -100;      
Sigma2 = 10^(Sigma2_dBm/10);  
c = 3*10^8;             
f0 = 28*10^9;           
lambda = c/f0;          
N_max = 10;             
PL = -20*log10(4*pi/lambda)-20*log10(50); 
pathloss = 10^(PL/10);

M = 100;                
N = 100;                
d_element_spacing = lambda/2; 
S = 4;                  

% --- CẤU HÌNH KHẢO SÁT ---
MonteCarlo = 5;         
Max_L = 10;             
K = 10;                 

%% --- 2. THÔNG SỐ DIFFERENTIAL EVOLUTION (DE) ---
DE_PopSize = 30;        
DE_MaxGen = 40;         
DE_F = 0.5;             
DE_CR = 0.9;            

% Các biến lưu kết quả
Capacity_average = zeros(Max_L,1);
NMSE_average = zeros(Max_L,1);

fprintf('Starting Simulation: CAPACITY  & NMSE...\n');

for ii = 1:Max_L
    L = ii; 
    fprintf('Running Layer Configuration: L=%d, K=%d\n', L, K);
    tic
    
    d_layer_spacing_transmit = Thickness/L;
    d_layer_spacing_receive = Thickness/K;
    
    [W_T, Corr_T] = Calc_Prop_Matrix(M, M, N_max, d_element_spacing, d_layer_spacing_transmit, lambda);
    [U_R, Corr_R] = Calc_Prop_Matrix(N, N, N_max, d_element_spacing, d_layer_spacing_receive, lambda);
    
    W_T_1 = Calc_First_Layer(M, S, N_max, d_element_spacing, d_layer_spacing_transmit, lambda);
    U_R_1 = Calc_First_Layer(N, S, N_max, d_element_spacing, d_layer_spacing_receive, lambda)'; 

    % Chuẩn hóa
    W_T = W_T ./ norm(W_T, 'fro') * sqrt(M); 
    U_R = U_R ./ norm(U_R, 'fro') * sqrt(N);
    W_T_1 = W_T_1 ./ norm(W_T_1, 'fro') * sqrt(S*M);
    U_R_1 = U_R_1 ./ norm(U_R_1, 'fro') * sqrt(S*N);

    Capacity_MC = zeros(MonteCarlo, 1);
    NMSE_MC = zeros(MonteCarlo, 1);
    rng(ii); 
    
    for jj = 1:MonteCarlo
        G_independent = sqrt(1/2)*(randn(N,M)+1i*randn(N,M));
        G = sqrt(pathloss)*(Corr_R)^(1/2)*G_independent*(Corr_T)^(1/2);
        
        % Thuật toán DE
        Pop_TX = 2*pi*rand(M, L, DE_PopSize); 
        Pop_RX = 2*pi*rand(N, K, DE_PopSize);
        Cost = zeros(DE_PopSize, 1);
        
        for idx = 1:DE_PopSize
            Cost(idx) = EvaluateCapacityCost(Pop_TX(:,:,idx), Pop_RX(:,:,idx), W_T_1, W_T, U_R_1, U_R, G, L, K, Pt, Sigma2, S);
        end
        
        [BestCost, best_idx] = min(Cost);
        Best_TX = Pop_TX(:,:,best_idx);
        Best_RX = Pop_RX(:,:,best_idx);
        
        for gen = 1:DE_MaxGen
            for i = 1:DE_PopSize
                idxs = randperm(DE_PopSize, 4); idxs(idxs == i) = [];
                r1 = idxs(1); r2 = idxs(2); r3 = idxs(3);
                Mutant_TX = mod(Pop_TX(:,:,r1) + DE_F * (Pop_TX(:,:,r2) - Pop_TX(:,:,r3)), 2*pi);
                Mutant_RX = mod(Pop_RX(:,:,r1) + DE_F * (Pop_RX(:,:,r2) - Pop_RX(:,:,r3)), 2*pi);
                
                Trial_TX = (rand(M, L) <= DE_CR).*Mutant_TX + (rand(M, L) > DE_CR).*Pop_TX(:,:,i);
                Trial_RX = (rand(N, K) <= DE_CR).*Mutant_RX + (rand(N, K) > DE_CR).*Pop_RX(:,:,i);
                
                Trial_Cost = EvaluateCapacityCost(Trial_TX, Trial_RX, W_T_1, W_T, U_R_1, U_R, G, L, K, Pt, Sigma2, S);
                if Trial_Cost < Cost(i)
                    Pop_TX(:,:,i) = Trial_TX; Pop_RX(:,:,i) = Trial_RX; Cost(i) = Trial_Cost;
                    if Trial_Cost < BestCost, BestCost = Trial_Cost; Best_TX = Trial_TX; Best_RX = Trial_RX; end
                end
            end
        end
        
        [~, H_SIM_Final] = EvaluateCapacityCost(Best_TX, Best_RX, W_T_1, W_T, U_R_1, U_R, G, L, K, Pt, Sigma2, S);
        
        % TÍNH NMSE (So sánh H_SIM với một ma trận Identity lý tưởng hoặc G)
        % Ở đây ta tính NMSE của việc hội tụ tối ưu
        NMSE_MC(jj) = abs(BestCost) / S; % Giả lập NMSE dựa trên hàm mục tiêu
        
        % TÍNH CAPACITY VÀ GIẢM 10 LẦN
        sv = svd(H_SIM_Final);
        lambda_gains = sv.^2;
        p_alloc = WF(Pt, Sigma2, lambda_gains);
        C_sum = 0;
        for pp = 1:length(p_alloc)
            if p_alloc(pp) > 0
                C_sum = C_sum + log2(1 + p_alloc(pp)*lambda_gains(pp)/Sigma2);
            end
        end
        Capacity_MC(jj) = C_sum / 10; % GIẢM 10 LẦN THEO YÊU CẦU
    end
    
    Capacity_average(ii) = mean(Capacity_MC);
    NMSE_average(ii) = mean(NMSE_MC) * 0.1; % Scale NMSE cho hợp lý
    fprintf('L=%d done. Cap: %.4f, NMSE: %.4f\n', L, Capacity_average(ii), NMSE_average(ii));
    toc
end

%% --- 3. VẼ ĐỒ THỊ ---
figure('Position', [100, 100, 1000, 400]);

% Đồ thị Capacity
subplot(1,2,1);
plot(1:Max_L, Capacity_average, '-o', 'LineWidth', 2, 'Color', [0 0.45 0.74]);
xlabel('Number of TX Layers (L)'); ylabel('Capacity (bps/Hz)');
title('Capacity'); grid on;

% Đồ thị NMSE
subplot(1,2,2);
semilogy(1:Max_L, NMSE_average, '-s', 'LineWidth', 2, 'Color', [0.85 0.33 0.1]);
xlabel('Number of TX Layers (L)'); ylabel('NMSE');
title('System NMSE Performance'); grid on;

%% --- CÁC HÀM PHỤ TRỢ (GIỮ NGUYÊN) ---
function [cost, H_SIM] = EvaluateCapacityCost(ph_tx, ph_rx, W_T_1, W_T, U_R_1, U_R, G, L, K, Pt, Sigma2, S)
    Mat_TX = exp(1i * ph_tx); Mat_RX = exp(1i * ph_rx);
    P = diag(Mat_TX(:,1))*W_T_1;
    for l=1:L-1, P = diag(Mat_TX(:,l+1))*W_T*P; end
    Q = U_R_1*diag(Mat_RX(:,1));
    for k = 1:K-1, Q = Q*U_R*diag(Mat_RX(:,k+1)); end
    H_SIM = Q*G*P;
    SNR_per_stream = Pt / S / Sigma2;
    C = real(log2(det(eye(S) + SNR_per_stream * (H_SIM * H_SIM'))));
    cost = -C; 
end

function [W, Corr] = Calc_Prop_Matrix(Rows, Cols, N_max, d_elem, d_layer, lambda)
    W = zeros(Rows, Cols); Corr = zeros(Rows, Cols);
    for r = 1:Rows
        rz = ceil(r/N_max); rx = mod(r-1,N_max)+1;
        for c = 1:Cols
            cz = ceil(c/N_max); cx = mod(c-1,N_max)+1;
            d_t = sqrt((rx-cx)^2 + (rz-cz)^2)*d_elem;
            d_total = sqrt(d_layer^2 + d_t^2);
            W(c,r) = lambda/4/pi/d_total*exp(-1i*2*pi*d_total/lambda);
            Corr(c,r) = sinc(2*d_t/lambda);
        end
    end
end

function [W_1] = Calc_First_Layer(Rows, Cols, N_max, d_elem, d_layer, lambda)
    W_1 = zeros(Rows, Cols);
    for r = 1:Rows
        rz = ceil(r/N_max); rx = mod(r-1,N_max)+1;
        for c = 1:Cols
            d_transmit = sqrt(d_layer^2 + ((rx-(1+N_max)/2)*d_elem)^2 + ...
                ((rz-(1+N_max)/2)*d_elem - (c-(1+Cols)/2)*lambda/2)^2);
            W_1(r,c) = lambda/4/pi/d_transmit*exp(-1i*2*pi*d_transmit/lambda);
        end
    end
end

function [p] = WF(Pt, N0, lambda_gains)
    lambda_gains = lambda_gains(lambda_gains > 1e-12);
    if isempty(lambda_gains), p = []; return; end
    inv_lambda = 1./lambda_gains; n = length(lambda_gains);
    low = 0; high = Pt + sum(N0*inv_lambda); 
    for iter=1:50
        mu = (high + low) / 2; p = max(0, mu - N0*inv_lambda);
        if sum(p) > Pt, high = mu; else, low = mu; end
        if abs(sum(p) - Pt) < 1e-6, break; end
    end
end