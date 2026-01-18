clc;
clearvars;
close all;

%% --- 1. THIẾT LẬP THÔNG SỐ HỆ THỐNG ---
% Giữ nguyên toàn bộ thông số vật lý như mã nguồn GD gốc
Thickness = 0.05;       
Pt = 10^(20/10);        
Sigma2 = 10^(-110/10);  
c = 3*10^8;             
f0 = 28*10^9;           
lambda = c/f0;          
N_max = 10;             
PL = -20*log10(4*pi/lambda)-35*log10(250); 
pathloss = 10^(PL/10);
M = 100;                
N = 100;                
d_element_spacing = lambda/2; 
S = 4;                  

% --- CẤU HÌNH SO SÁNH ---
MonteCarlo = 10;        % Giữ nguyên như GD (10 lần chạy độc lập)
Max_L = 10;             % Giữ nguyên như GD (Khảo sát từ 1 đến 10 lớp)
K = 10;                 % Giữ nguyên như GD (RX-SIM cố định 10 lớp)

%% --- 2. THÔNG SỐ GENETIC ALGORITHM (GA) ---
% Cấu hình để tương đương nỗ lực tính toán với GD
GA_PopSize = 80;        % Kích thước quần thể
GA_MaxGen = 50;         % Tương đương số vòng lặp hiệu quả của GD (do step decay)
GA_MutRate = 0.2;       % Tỷ lệ đột biến
GA_CrossRate = 0.8;     % Tỷ lệ lai ghép
GA_Elitism = true;      % Giữ lại cá thể tốt nhất
Mutation_Scale = 0.1;   % Độ lớn bước nhảy đột biến

% Các biến lưu kết quả
NMSE_average = zeros(Max_L,1);
Capacity_average = zeros(Max_L,1);

fprintf('Starting Simulation comparing with GD settings...\n');
fprintf('MonteCarlo: %d, MaxGen: %d (approx GD iterations)\n', MonteCarlo, GA_MaxGen);

for ii = 1:Max_L
    L = ii; % Số lớp TX-SIM thay đổi
    fprintf('Running Layer Configuration: L=%d, K=%d\n', L, K);
    tic
    
    % Khởi tạo các ma trận truyền dẫn vật lý (như cũ)
    W_T = zeros(M,M); Corr_T = zeros(M,M);
    U_R = zeros(N,N); Corr_R = zeros(N,N);
    d_layer_spacing_transmit = Thickness/L;
    d_layer_spacing_receive = Thickness/K;
    W_T_1 = zeros(M,S); U_R_1 = zeros(S,N);
    
    % --- Tính toán W_T, U_R (Giữ nguyên logic vật lý) ---
    for mm1 = 1:M
        m_z = ceil(mm1/N_max); m_x = mod(mm1-1,N_max)+1;
        for mm2 = 1:M
            n_z = ceil(mm2/N_max); n_x = mod(mm2-1,N_max)+1;
            d_temp = sqrt((m_x-n_x)^2 + (m_z-n_z)^2)*d_element_spacing;
            d_temp2 = sqrt(d_layer_spacing_transmit^2 + d_temp^2);
            W_T(mm2,mm1) = lambda/4/pi/d_temp2*exp(-1i*2*pi*d_temp2/lambda);
            Corr_T(mm2,mm1) = sinc(2*d_temp/lambda);
        end
    end
    for nn1 = 1:N
        m_z = ceil(nn1/N_max); m_x = mod(nn1-1,N_max)+1;
        for nn2 = 1:N
            n_z = ceil(nn2/N_max); n_x = mod(nn2-1,N_max)+1;
            d_temp = sqrt((m_x-n_x)^2 + (m_z-n_z)^2)*d_element_spacing;
            d_temp2 = sqrt(d_layer_spacing_receive^2 + d_temp^2);
            U_R(nn2,nn1) = lambda/4/pi/d_temp2*exp(-1i*2*pi*d_temp2/lambda);
            Corr_R(nn2,nn1) = sinc(2*d_temp/lambda);
        end
    end
    for mm = 1:M
        m_z = ceil(mm/N_max); m_x = mod(mm-1,N_max)+1;
        for nn = 1:S
d_transmit = sqrt(d_layer_spacing_transmit^2 + ((m_x-(1+N_max)/2)*d_element_spacing)^2 + ((m_z-(1+N_max)/2)*d_element_spacing - (nn-(1+S)/2)*lambda/2)^2);
            W_T_1(mm,nn) = lambda/4/pi/d_transmit*exp(-1i*2*pi*d_transmit/lambda);
        end
    end
    for mm = 1:N
        m_z = ceil(mm/N_max); m_x = mod(mm-1,N_max)+1;
        for nn = 1:S
            d_receive = sqrt(d_layer_spacing_receive^2 + ((m_x-(1+N_max)/2)*d_element_spacing)^2 + ((m_z-(1+N_max)/2)*d_element_spacing - (nn-(1+S)/2)*lambda/2)^2);
            U_R_1(nn,mm) = lambda/4/pi/d_receive*exp(-1i*2*pi*d_receive/lambda);
        end
    end
    
    % Vòng lặp Monte Carlo (10 lần như GD)
    NMSE_MC = zeros(MonteCarlo, 1);
    Capacity_MC = zeros(MonteCarlo, 1);
    
    rng(1); % Seed cố định để so sánh công bằng
    
    for jj = 1:MonteCarlo
        % Tạo kênh truyền ngẫu nhiên (Giống hệt GD)
        G_independent = sqrt(1/2)*(randn(N,M)+1i*randn(N,M));
        G = sqrt(pathloss)*(Corr_R)^(1/2)*G_independent*(Corr_T)^(1/2);
        [~, G_svd, ~] = svd(G);
        H_true = G_svd(1:S,1:S); 
        H_true_vec = vec(H_true);
        Norm_H = norm(H_true_vec)^2;
        h_diag = diag(H_true);
        
        if S == 1
            PA_WF = Pt;
        else
            [PA_WF] = WF(Pt, Sigma2, h_diag);
        end
        
        %% === BẮT ĐẦU GA (Thay thế vòng lặp while của GD) ===
        
        % 1. Khởi tạo quần thể
        Pop_TX_Phase = 2*pi*rand(M, L, GA_PopSize); 
        Pop_RX_Phase = 2*pi*rand(N, K, GA_PopSize);
        Cost = zeros(GA_PopSize, 1);
        
        BestCost = inf;
        Best_TX_Phase = zeros(M, L);
        Best_RX_Phase = zeros(N, K);
        Best_Factor = 1;
        Best_H_SIM = zeros(S,S);
        
        % Vòng lặp thế hệ (Tương đương vòng lặp while của GD)
        for gen = 1:GA_MaxGen
            
            % 2. Đánh giá độ thích nghi
            for idx = 1:GA_PopSize
                ph_tx = Pop_TX_Phase(:,:,idx);
                ph_rx = Pop_RX_Phase(:,:,idx);
                Mat_TX = exp(1i * ph_tx);
                Mat_RX = exp(1i * ph_rx);
                
                P = diag(Mat_TX(:,1))*W_T_1;
                for l=1:L-1
                    P = diag(Mat_TX(:,l+1))*W_T*P;
                end
                Q = U_R_1*diag(Mat_RX(:,1));
                for k = 1:K-1
                    Q = Q*U_R*diag(Mat_RX(:,k+1));
                end
                
                H_SIM = Q*G*P;
                H_SIM_vec = vec(H_SIM);
                Factor = (H_SIM_vec'*H_SIM_vec)\H_SIM_vec'*H_true_vec;
                
                Cost(idx) = norm(Factor*H_SIM_vec - H_true_vec)^2 / Norm_H;
                
                if Cost(idx) < BestCost
                    BestCost = Cost(idx);
                    Best_TX_Phase = ph_tx;
                    Best_RX_Phase = ph_rx;
                    Best_Factor = Factor;
                    Best_H_SIM = H_SIM;
                end
            end
% 3. Tạo thế hệ mới
            New_Pop_TX = zeros(M, L, GA_PopSize);
            New_Pop_RX = zeros(N, K, GA_PopSize);
            
            start_idx = 1;
            if GA_Elitism
                New_Pop_TX(:,:,1) = Best_TX_Phase;
                New_Pop_RX(:,:,1) = Best_RX_Phase;
                start_idx = 2;
            end
            
            for i = start_idx:GA_PopSize
                p1_idx = TournamentSelect(Cost, 3);
                p2_idx = TournamentSelect(Cost, 3);
                
                Parent1_TX = Pop_TX_Phase(:,:,p1_idx);
                Parent1_RX = Pop_RX_Phase(:,:,p1_idx);
                Parent2_TX = Pop_TX_Phase(:,:,p2_idx);
                Parent2_RX = Pop_RX_Phase(:,:,p2_idx);
                
                if rand() < GA_CrossRate
                    Mask_TX = rand(M, L) > 0.5;
                    Child_TX = Parent1_TX .* Mask_TX + Parent2_TX .* (~Mask_TX);
                    Mask_RX = rand(N, K) > 0.5;
                    Child_RX = Parent1_RX .* Mask_RX + Parent2_RX .* (~Mask_RX);
                else
                    Child_TX = Parent1_TX;
                    Child_RX = Parent1_RX;
                end
                
                if rand() < GA_MutRate
                    Noise_TX = Mutation_Scale * randn(M, L);
                    Child_TX = mod(Child_TX + Noise_TX, 2*pi);
                    Noise_RX = Mutation_Scale * randn(N, K);
                    Child_RX = mod(Child_RX + Noise_RX, 2*pi);
                end
                
                New_Pop_TX(:,:,i) = Child_TX;
                New_Pop_RX(:,:,i) = Child_RX;
            end
            Pop_TX_Phase = New_Pop_TX;
            Pop_RX_Phase = New_Pop_RX;
        end
        %% === KẾT THÚC GA ===
        
        NMSE_MC(jj) = BestCost;
        
        % Tính dung lượng
        C_single_stream = zeros(S,1);
        Factor = Best_Factor;
        H_SIM_Final = Best_H_SIM;
        
        for pp = 1:S
            Signal = PA_WF(pp)*abs(Factor*H_SIM_Final(pp,pp))^2;
            Interference = abs(Factor*H_SIM_Final(pp,:)).^2*PA_WF - Signal;
            C_single_stream(pp) = log2(1 + Signal / (Sigma2 + Interference));
        end
        Capacity_MC(jj) = sum(C_single_stream);
    end
    
    NMSE_average(ii) = mean(NMSE_MC);
    Capacity_average(ii) = mean(Capacity_MC);
    fprintf('L=%d done. NMSE: %.4f, Cap: %.2f\n', L, NMSE_average(ii), Capacity_average(ii));
    toc
end

%% --- VẼ ĐỒ THỊ ---
figure;
plot(1:Max_L, NMSE_average, '-o', 'LineWidth', 2);
xlabel('Number of TX Metasurface Layers (L)');
ylabel('NMSE');
title('Channel Fitting NMSE (GA - 30 Gen)');
grid on;

figure;
plot(1:Max_L, Capacity_average, '-s', 'LineWidth', 2);
xlabel('Number of TX Metasurface Layers (L)');
ylabel('Capacity (bps/Hz)');
title('System Capacity (GA - 30 Gen)');
grid on;

%% --- HÀM PHỤ TRỢ ---
function idx = TournamentSelect(costs, k)
    popSize = length(costs);
    candidates = randi(popSize, k, 1);
[~, best_in_group] = min(costs(candidates));
    idx = candidates(best_in_group);
end

function [p] = WF(Pt, N0, lambda)
    inv_lambda_sq = 1./(abs(lambda).^2);
    n = length(lambda);
    p = zeros(n,1);
    low = 0; high = Pt + sum(N0*inv_lambda_sq); 
    while (high - low) > 1e-5
        mu = (high + low) / 2;
        p = max(0, mu - N0*inv_lambda_sq);
        if sum(p) > Pt
            high = mu;
        else
            low = mu;
        end
    end
end