function [CSI_out, CVI_out, t_out] = PRSA_CSI_CVI(RR, t_RR, wind)
% wind = 15s;
%% 1. 加载ECG数据并检测R峰
% 假设ecg_data已加载（5分钟ECG信号）
% ecg = load('abdlm_ecg.txt');
% ecg_hrv = load('abdlm_ecg_hrv.mat');
% fs = 2000; % ECG采样率（Hz）
% T_RR = ecg_hrv.Res.HRV.Data.T_RR;
% qrs_location = round(fs*T_RR);
% RR = ecg_hrv.Res.HRV.Data.RR;
% R_peaks = qrs_location;

% time_stamps = cumsum([0; RR]); % 转换为时间戳（秒）
% t_RR = time_stamps(2:end);
Fs = 4;
time = t_RR(1) : 1 / Fs : t_RR(end);
%% 计算全部RR间期序列的减速力、加速力
[DC0, AC0] = prsa_analysis(RR);

%% 计算减速力、加速力序列
t1 = time(1);
t2 = t1 +  wind;
ixs = find(t_RR > t2);
nt = length(ixs)-1;

DC1 = zeros(1,nt);
AC1 = zeros(1,nt);
t_C = zeros(1,nt);

for k = 1 : nt
    i = ixs(k); 

    t2 = t_RR(i);
    t1 = t_RR(i)-wind;
    ix = find(t_RR >= t1 & t_RR<= t2);
    
%     sd=diff(RR(ix)); 
%     SD1(k) = sqrt(0.5*std(sd)^2);
%     SD2(k) = sqrt(2*(std(RR(ix))^2)-(0.5*std(sd)^2));
    RR_win = RR(ix);
    [dc, ac] = prsa_analysis(RR_win);
    DC1(k) = dc;
    AC1(k) = ac;
    t_C(k) = t2;

end

DC1 = DC1 - mean(DC1) + DC0;
AC1 = AC1 - mean(AC1) + AC0;

% CVI = SD1.*SD2 * 100;
% CSI = SD2./SD1;


CVI = DC1 * 1000;
CSI = AC1 * 1000;
t_out = t_C(1) : 1 / Fs : t_C(end);
CVI_out = interp1(t_C, CVI, t_out, 'Spline');
CSI_out = interp1(t_C, CSI, t_out, 'Spline');
end

% %% 参数设置
% L = length(ecg)/fs;
% total_time = L; % 总时长（秒）
% window_length = 30; % 窗口长度（秒）
% step = 1; % 滑动步长（秒）
% 
% %% 2. 计算RR间期和时间戳
% RR_intervals = diff(R_peaks)/fs*1000; % 转换为毫秒
% time_stamps = cumsum([0; RR_intervals/1000]); % 转换为时间戳（秒）
% [DC0, AC0] = prsa_analysis(RR_intervals);
% %% 3. 生成窗口中心时间点
% window_centers = 15:step:(total_time-15); % 15-285秒
% n_windows = length(window_centers);
% DC = nan(n_windows, 1);
% AC = nan(n_windows, 1);
% 
% %% 4. 主处理循环
% for i = 1:n_windows
%     % 计算窗口边界
%     win_start = window_centers(i) - window_length/2;
%     win_end = window_centers(i) + window_length/2;
%     
%     % 提取窗口内RR间期
%     in_window = (time_stamps(1:end-1) >= win_start) & (time_stamps(1:end-1) < win_end);
%     RR_win = RR_intervals(in_window);
%     
%     % 执行PRSA计算
%     if length(RR_win) >= 20 % 最少需要50个RR间期
%         [dc, ac] = prsa_analysis(RR_win);
%         DC(i) = dc;
%         AC(i) = ac;
%     end
% end
% 
% DCD = DC - mean(DC) + DC0;
% ACD = AC + mean(AC) + AC0;
% % %% 5. 插值到1秒分辨率
% % full_time = 0:total_time-1;
% % DC_interp = interp1(window_centers, DC, full_time, 'linear', 'extrap');
% % AC_interp = interp1(window_centers, AC, full_time, 'linear', 'extrap');
% 
% %% 6. 可视化结果
% figure;
% subplot(211)
% plot(DCD)
% title('DC Time Series (1s resolution)')
% xlabel('Time (s)')
% 
% subplot(212)
% plot(ACD)
% title('AC Time Series (1s resolution)')
% xlabel('Time (s)')

%% PRSA分析函数
%% 修改后的prsa_analysis函数
function [DC, AC] = prsa_analysis(RR)
    L = 8;
    expected_length = 2*L + 1;
    % 初始化加速/减速点存储
    anchor_DC = [];
    anchor_AC = [];
    % 寻找加速/减速点（排除首尾两个间期）
    for i = 2:length(RR)
        current_RR = RR(i);
        prev_RR = RR(i-1);
        % 加速点判定：当前间期比前一个缩短
        if current_RR < prev_RR%0.95*prev_RR
            anchor_AC(end+1) = i;
        elseif current_RR > prev_RR%1.05*prev_RR
            % 减速点判定：当前间期比前一个延长
            anchor_DC(end+1) = i;
        end
    end
    
    % DC计算
    if ~isempty(anchor_DC)
        segments_DC = nan(length(anchor_DC), expected_length);
        for j = 1:length(anchor_DC)
            idx = anchor_DC(j);
            % 确保 idx 为整数
            idx = round(idx); 
            start_idx = max(1, idx - L);
            % 确保 start_idx 为整数
            start_idx = round(start_idx); 
            end_idx = min(length(RR), idx + L);
            % 确保 end_idx 为整数
            end_idx = round(end_idx); 
            valid_segment = RR(start_idx:end_idx);
            
            % 计算填充量
            pad_left = round(L - (idx - start_idx));
            pad_right = round(L - (end_idx - idx));
            
            % 构建完整片段
            full_segment = [nan(pad_left,1); valid_segment; nan(pad_right,1)];
            segments_DC(j,:) = full_segment(1:expected_length)'; 
        end
        X_DC = nanmean(segments_DC, 1);
        DC = (X_DC(L+1) + X_DC(L+2) - X_DC(L) - X_DC(L-1))/4;
    else
        DC = NaN;
    end
    
    % AC计算（相同逻辑）
    if ~isempty(anchor_AC)
        segments_AC = nan(length(anchor_AC), expected_length);
        for j = 1:length(anchor_AC)
            idx = anchor_AC(j);
            % 确保 idx 为整数
            idx = round(idx); 
            start_idx = max(1, idx - L);
            % 确保 start_idx 为整数
            start_idx = round(start_idx); 
            end_idx = min(length(RR), idx + L);
            % 确保 end_idx 为整数
            end_idx = round(end_idx); 
            valid_segment = RR(start_idx:end_idx);
            
            pad_left = round(L - (idx - start_idx));
            pad_right = round(L - (end_idx - idx));
            
            full_segment = [nan(pad_left,1); valid_segment; nan(pad_right,1)];
            segments_AC(j,:) = full_segment(1:expected_length)';
        end
        X_AC = nanmean(segments_AC, 1);
%         AC = abs((X_AC(L+1) + X_AC(L+2) - X_AC(L) - X_AC(L-1))/4);
         AC = (X_AC(L+1) + X_AC(L+2) - X_AC(L) - X_AC(L-1))/4;
    else
        AC = NaN;
    end
end