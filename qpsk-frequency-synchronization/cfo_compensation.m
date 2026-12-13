close all; clear; clc;
rng(1);

%% Parameters
m       = 5;         % Half-span of the RRC filter (total span = 2*m symbols)
alpha   = 0.5;       % Roll-off factor (e.g., 0.5)
L       = 10;        % Oversampling factor (10 samples per symbol)
Nb      = 50000;     % Number of QPSK symbols
T       = 1;         % Symbol period (normalized)
Delta_f = 0.02;      % CFO (carrier frequency offset)
phi     = 0;         % Phase offset
tau     = 0;         % SPO (0 ≤ tau < 1)
Ts      = T / L;     % Sampling interval
M       = 4;         % QPSK (M=4)

%% QPSK Signal
a_k = randi([0 3], 1, Nb); 
b_k = pskmod(a_k, M, 0, 'gray');  % QPSK modulation

%% Figure(1) & Figure(2) Settings
figure(1); clf; set(gcf, 'Name', 'Before CFO Compensation','NumberTitle','off');
figure(2); clf; set(gcf, 'Name', 'After CFO Compensation','NumberTitle','off');
subplot_k = 0;

%% Loop: N_fft factor (1 and 10) & SNR_dB (0, 10, 20)
for N_fft_factor = [1 10]
    for SNR_dB = [0 10 20]
        
        subplot_k = subplot_k + 1;
        
        %% 1) TX Filtering
        b_upsampled = upsample(b_k, L);
        p = rcosdesign(alpha, 2*m, L);
        x_n = conv(b_upsampled, p); 
        % Time vector (causal):
        t_x = ((0:length(x_n)-1) - m*L) / L;
        
        %% 2) Applying CFO + Phase Offset
        y_n = x_n .* exp(1i*(2*pi*Delta_f*t_x + phi));
        
        %% 3) Add noise according to SNR
        SNR_linear = 10^(SNR_dB/10);
        No = 1 / (2*SNR_linear);  % Unit symbol energy, two bits per symbol
        noise = sqrt(No/2)*(randn(size(y_n)) + 1i*randn(size(y_n)));
        r_n = y_n + noise;
        
        %% 4) Matched Filter (RX)
        z_cur = conv(r_n, p);
        t_z = ((0:length(z_cur)-1) - 2*m*L) / L;  % Total delay = 2*m*L
       
        %% 5) CFO Estimation (M-th Law) based on noisy z_cur
        N_z = length(z_cur);
        fft_size = N_fft_factor * N_z;  % N_fft = factor * N_z
        z_powered = z_cur.^4;  % QPSK => M=4
        Zfft = abs(fftshift(fft(z_powered, fft_size)));
        fs = 1/Ts;  % Sampling frequency: L (since Ts = T/L)
        freq_axis = (-floor(fft_size/2):ceil(fft_size/2)-1)*fs/fft_size;
        
        [~, idxMax] = max(Zfft);
        freq_est = freq_axis(idxMax) / M;  % CFO estimation
        
        %% 6) CFO Compensation
        % Compensation signal: exp(-j*2*pi*freq_est * t_z)
        z_compensated = z_cur .* exp(-1i*(2*pi*freq_est*t_z));
        
        %% 7) Downsample (SPO=0 => offset = round(tau*L))
        Te_offset = round(tau*L);
        sample_idx = 2*m*L + (0:Nb-1)*L + Te_offset + 1;
        
        d_before = z_cur(sample_idx);          % Before compensation
        d_after  = z_compensated(sample_idx);    % After compensation
        
        %% 8) Demodulation and BER
        q_hat_before = pskdemod(d_before, M, 0, 'gray');
        [~, ber_before] = biterr(a_k, q_hat_before, 2);
        
        q_hat_after = pskdemod(d_after, M, 0, 'gray');
        [~, ber_after] = biterr(a_k, q_hat_after, 2);
        
        %% Figure(1): Before CFO Compensation
        figure(1);
        sgtitle('Before CFO Compensation','Interpreter','tex');
        subplot(2,3,subplot_k);
        plot(real(d_before), imag(d_before), 'b.', 'MarkerSize',3); grid on;
        axis([-1.2 1.2 -1.2 1.2]);
        title({['Eb/N0 = ' num2str(SNR_dB) ' dB'], ['BER = ' num2str(ber_before)]}, 'Interpreter','tex');
        xlabel('In-Phase','Interpreter','latex'); ylabel('Quadrature','Interpreter','latex');
        
        %% Figure(2): After CFO Compensation

        figure(2);
        sgtitle('After CFO Compensation','Interpreter','tex');
        subplot(2,3,subplot_k);
        plot(real(d_after), imag(d_after), 'r.', 'MarkerSize',3); grid on;
        axis([-1.2 1.2 -1.2 1.2]);
        title({['N_{fft} = ' num2str(N_fft_factor) 'N,'], ...
               ['\Deltaf_{est} = ' num2str(freq_est, '%.5f')], ...
               ['BER = ' num2str(ber_after)]}, 'Interpreter','tex');
        xlabel('In-Phase','Interpreter','latex'); ylabel('Quadrature','Interpreter','latex');
    end
end

%% ====================== PART (e): BER vs. SNR ======================
% In this section, for an SNR range of 0:2:20 dB, 
% CFO estimation and compensation are performed again and the BER is computed for two
% different FFT sizes:
%   (A) N_fft = N_z   (i.e., fft_size = length(z_n))
%   (B) N_fft = 10 * N_z
% Finally, the theoretical QPSK BER curve is plotted along with the results in Figure(3).

figure(3); clf; hold on;
set(gcf, 'Name', 'BER vs. SNR (Part e)', 'NumberTitle', 'off');

SNR_range = 0:2:20;  % SNR range in dB
ber_NfftN   = zeros(size(SNR_range));
ber_Nfft10N = zeros(size(SNR_range));

% Fixed parameters (redefined for PART e; parameters are the same as in PART a-d)
m       = 5;         % Half-span of the filter
alpha   = 0.5;       % Roll-off factor
L       = 10;        % Oversampling factor (10 samples per symbol)
Nb      = 50000;     % Number of symbols
T       = 1;         % Symbol duration
Delta_f = 0.02;      % CFO
phi     = 0;         % Phase offset
tau     = 0;         % SPO (here 0)
Ts      = T / L;     % Sampling interval
M       = 4;         % For QPSK

% RRC filter (same)
p = rcosdesign(alpha, 2*m, L);

% QPSK data: re-create (seed can be set for reproducibility)
rng(1);  % For reproducibility
a_k = randi([0 3], 1, Nb);
b_k = pskmod(a_k, M, 0, 'gray');

% SNR loop
for iSNR = 1:length(SNR_range)
    curSNR_dB = SNR_range(iSNR);
    curSNR_lin = 10^(curSNR_dB/10);
    
    %% TX Operations
    % Oversampling and RRC filtering
    b_up = upsample(b_k, L);           % 1 x (Nb*L)
    x_n  = conv(b_up, p);              % TX signal, 1 x N_x
    % Time vector: to make it causal, group delay = m*L
    t_x = ((0:length(x_n)-1) - m*L) / L; 
    
    % CFO and phase offset (T = 1 symbol duration)
    y_n = x_n .* exp(1i*(2*pi*Delta_f*t_x + phi));
    
    %% Adding AWGN
    noiseVar = 1 / (2*curSNR_lin);  % Eb/N0 with unit symbol energy
    noise = sqrt(noiseVar/2) * (randn(1, length(y_n)) + 1i*randn(1, length(y_n)));
    r_n = y_n + noise;
    
    %% Matched Filter (RX)
    z_n = conv(r_n, p);           % Matched filter output, 1 x N_z
    t_z = ((0:length(z_n)-1) - 2*m*L) / L;  % Total delay = 2*m*L (because of both TX and RX filters)
    N_z = length(z_n);
    
    %% Symbol-based Sampling
    Te_offset = round(tau * L);    % tau = 0 here
    sample_indices = 2*m*L + (0:Nb-1)*L + Te_offset + 1;
    sample_indices = sample_indices(sample_indices <= N_z);  % Boundary check
    
    %% (A) Case: N_fft = N_z
    fft_size1 = N_z;
    % CFO estimation: take the 4th power of the signal for QPSK
    z_pow1 = z_n.^4;
    % Apply DFT (centered with fftshift)
    FFT1 = fftshift(fft(z_pow1, fft_size1));
    magFFT1 = abs(FFT1);
    [~, ind1] = max(magFFT1);
    fs = 1/Ts;  % Sampling frequency; Fs = L, since Ts = T/L
    % Frequency axis: step size: fs/fft_size1
    freq_axis1 = (-floor(fft_size1/2):ceil(fft_size1/2)-1)*fs/fft_size1;
    f_est1 = freq_axis1(ind1) / M;  % CFO estimation
    % CFO compensation
    z_comp1 = z_n .* exp(-1i*2*pi*f_est1*t_z);
    d1 = z_comp1(sample_indices);
    q_hat1 = pskdemod(d1, M, 0, 'gray');
    minLen1 = min(length(q_hat1), length(a_k));
    [~, ber_val1] = biterr(a_k(1:minLen1), q_hat1(1:minLen1), 2);
    ber_NfftN(iSNR) = ber_val1;
    
    %% (B) Case: N_fft = 10 * N_z
    fft_size2 = 10 * N_z;
    z_pow2 = z_n.^4;
    FFT2 = fftshift(fft(z_pow2, fft_size2));
    magFFT2 = abs(FFT2);
    [~, ind2] = max(magFFT2);
    freq_axis2 = (-floor(fft_size2/2):ceil(fft_size2/2)-1)*fs/fft_size2;
    f_est2 = freq_axis2(ind2) / M;
    % CFO compensation
    z_comp2 = z_n .* exp(-1i*2*pi*f_est2*t_z);
    d2 = z_comp2(sample_indices);
    q_hat2 = pskdemod(d2, M, 0, 'gray');
    minLen2 = min(length(q_hat2), length(a_k));
    [~, ber_val2] = biterr(a_k(1:minLen2), q_hat2(1:minLen2), 2);
    ber_Nfft10N(iSNR) = ber_val2;
end

%% Theoretical QPSK BER (AWGN)
SNR_lin_range = 10.^(SNR_range/10);
ber_theo = 0.5 * erfc( sqrt(SNR_lin_range) );

%% Plotting: Figure(3)
figure(3); clf;
semilogy(SNR_range, ber_NfftN, 'r-o', 'LineWidth',2); hold on;
semilogy(SNR_range, ber_Nfft10N, 'r-d', 'LineWidth',2);
semilogy(SNR_range, ber_theo, 'k--', 'LineWidth',2);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
grid on; axis([0 20 1e-6 1]);
legend('N_{fft} = N','N_{fft} = 10N','Theo.');
title('BER vs. SNR for CFO Compensation (Part e)','Interpreter','tex');

