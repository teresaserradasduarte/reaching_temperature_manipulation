%% ========================================================================
% --- STEP 4 (MACRO): POOL FULL-TRIAL PC1 DYNAMICS ACROSS MICE & SESSIONS -
% =========================================================================
clear; close all; clc;

%% ------------------------------------------------------------------------
% 1. CONFIGURATION & SETUP
% -------------------------------------------------------------------------
group = '20260404_WatchesGroup';
animals = {'Casio', 'AudemarsPiguet', 'Hublot', 'FredericConstant', 'PatekPhillipe', 'Tissot'};
n_mice = length(animals);
n_sess = 5;
sess_type = 'TM';

mat_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\var_files', group);
out_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files', group, 'group', 'trials_macro');
if ~exist(out_folder, "dir"), mkdir(out_folder); end

% Analysis parameters
global_trials_to_exclude = 10;
pc1_amp_threshold = 50;
cond_names_str = ["Warm", "Base", "Cool", "Cold"];
regions_str    = ["BG", "CB"];

% Master Table Initialization
master_trial_table = table();

%% ------------------------------------------------------------------------
% 2. THE BIG LOOP: EXTRACT AND POOL DATA
% -------------------------------------------------------------------------
disp('Starting Macro Trial Pooling...');

for m = 1:n_mice
    mouse_name = sprintf('%i_%s', m, animals{m});

    for s = 1:n_sess
        session_name = sprintf('%s%i', sess_type, s);

        data_path = fullfile(mat_folder, mouse_name, session_name, 'session_reaching_data_paw.mat');
        log_path  = fullfile(mat_folder, mouse_name, session_name, 'log_behavior.mat');

        % Check if files exist for this session
        if ~exist(data_path, 'file') || ~exist(log_path, 'file')
            continue;
        end

        disp(['Processing: ', mouse_name, ' | ', session_name]);

        load(data_path, 'trials', 'session');
        load(log_path, 'BG_base', 'BG_warm', 'BG_cool', 'BG_cold', ...
            'CB_base', 'CB_warm', 'CB_cool', 'CB_cold');

        frame_rate = session.video.frame_rate;
        time_step  = 1 / frame_rate;
        trial_start_times = trials.sync.timestamp_delivered;
        smooth_window = round(frame_rate * 0.10); % 100ms smoothing

        % Map structs dynamically
        regions_data(1).blocks = {BG_warm, BG_base, BG_cool, BG_cold};
        regions_data(2).blocks = {CB_warm, CB_base, CB_cool, CB_cold};

        for r_idx = 1:2
            target_region = regions_str(r_idx);
            reg_blocks = regions_data(r_idx).blocks;

            % --- A. Gather all valid trial XYZ for Global PCA ---
            all_xyz = [];
            valid_trials_per_cond = cell(4, 1);

            for c = 1:4
                cond_ts = reg_blocks{c}.timstamps;
                if ~isempty(cond_ts)
                    c_trials = [];
                    for b_idx = 1:size(cond_ts, 1)
                        t_start = cond_ts(b_idx, 1);
                        t_end   = cond_ts(b_idx, 2);
                        v_trials = find(trial_start_times > t_start & trial_start_times < t_end);
                        v_trials(v_trials <= global_trials_to_exclude) = [];
                        c_trials = [c_trials; v_trials];
                    end
                    valid_trials_per_cond{c} = c_trials;

                    % Accumulate XYZ to build the PCA space
                    for t_i = 1:length(c_trials)
                        t = c_trials(t_i);
                        siz = trials.size_trial(t);
                        all_xyz = [all_xyz; squeeze(trials.ppDom_paw(1:siz, 1:3, t))];
                    end
                end
            end

            % --- B. Run PCA for this Region/Session ---
            if isempty(all_xyz), continue; end
            [coeff, ~, ~, ~, ~] = pca(all_xyz, 'Rows', 'complete');
            mu = mean(all_xyz, 1, 'omitnan');

            % --- C. Project Trials and Calculate Metrics ---
            for c = 1:4
                c_trials = valid_trials_per_cond{c};
                n_tr = length(c_trials);
                if n_tr == 0, continue; end

                % Preallocate temporary arrays for this block
                tmp_mouse  = repmat(m, n_tr, 1);
                tmp_sess   = repmat(s, n_tr, 1);
                tmp_trial  = c_trials;
                tmp_reg    = repmat(target_region, n_tr, 1);
                tmp_temp   = repmat(cond_names_str(c), n_tr, 1);
                tmp_dc     = nan(n_tr, 1);
                tmp_updur  = cell(n_tr, 1);

                % ---> NEW: Arrays to store the raw traces for verification <---
                tmp_time   = cell(n_tr, 1);
                tmp_raw    = cell(n_tr, 1);
                tmp_smooth = cell(n_tr, 1);
                tmp_bin    = cell(n_tr, 1);

                for t_i = 1:n_tr
                    t = c_trials(t_i);
                    siz = trials.size_trial(t);
                    xyz = squeeze(trials.ppDom_paw(1:siz, 1:3, t));

                    centered = xyz - mu;
                    pc1 = centered * coeff(:, 1);

                    if all(isnan(pc1)), continue; end

                    % -----------------------------------------------------
                    % --- DERIVATIVE-BASED ONSET/OFFSET DETECTION ---
                    % -----------------------------------------------------
                    % Smooth PC1 and calculate its derivative (velocity of PC1)
                    pc1_smooth = smoothdata(pc1, 'gaussian', smooth_window);
                    d_pc1      = gradient(pc1_smooth);

                    % 1. Find core regions that cross the HIGH amplitude threshold
                    is_high = pc1_smooth > pc1_amp_threshold;
                    diff_high = diff([0; is_high; 0]);
                    high_starts = find(diff_high == 1);
                    high_ends   = find(diff_high == -1) - 1;

                    bin_trace = false(size(pc1_smooth));

                    % 2. Expand each core region using the derivative
                    for b = 1:length(high_starts)
                        idx_start = high_starts(b);
                        % Backtrack onset: slope is positive, go back until slope flattens (<= 0)
                        while idx_start > 1 && d_pc1(idx_start) > 0
                            idx_start = idx_start - 1;
                        end

                        idx_end = high_ends(b);
                        % Forward-track offset: slope is negative, go forward until slope flattens (>= 0)
                        while idx_end < length(d_pc1) && d_pc1(idx_end) < 0
                            idx_end = idx_end + 1;
                        end

                        % Mark this entire expanded bout as an active state
                        bin_trace(idx_start:idx_end) = true;
                    end
                    % -----------------------------------------------------

                    % Duty Cycle
                    valid_frames = sum(~isnan(pc1));
                    if valid_frames > 0
                        tmp_dc(t_i) = sum(bin_trace) / valid_frames;
                    end

                    % Up State Durations
                    diff_bin = diff([0; bin_trace; 0]);
                    starts = find(diff_bin == 1);
                    ends = find(diff_bin == -1) - 1;
                    tmp_updur{t_i} = (ends - starts + 1) * time_step;

                    % Store Traces for Verification Plots
                    tmp_time{t_i}   = (0:(length(pc1)-1))' * time_step;
                    tmp_raw{t_i}    = pc1;
                    tmp_smooth{t_i} = pc1_smooth;
                    tmp_bin{t_i}    = bin_trace;
                end

                % Construct temp table and append to master
                T_tmp = table(tmp_mouse, tmp_sess, tmp_trial, tmp_reg, tmp_temp, tmp_dc, tmp_updur, ...
                    tmp_time, tmp_raw, tmp_smooth, tmp_bin, ...
                    'VariableNames', {'mouse', 'session', 'trial', 'region', 'temp', ...
                    'duty_cycle', 'up_durations', ...
                    'time_vec', 'pc1_raw', 'pc1_smooth', 'pc1_bin'});

                master_trial_table = [master_trial_table; T_tmp];
            end
        end
    end
end

disp('Pooling Complete! Master Trial Table created.');

%% ========================================================================
% --- 3. USER SELECTION: FILTER THE TABLE ---
% =========================================================================
mouse_id = 'all'; % Set to specific ID (e.g., 3) or 'all'
%mouse_id = 6; % Set to specific ID (e.g., 3) or 'all'
sesses   = 1:5;

if strcmp(mouse_id, 'all')
    mouse_name = 'all_pooled';
    idx_mouse = true(height(master_trial_table), 1);
else
    mouse_name = animals{mouse_id};
    idx_mouse = ismember(master_trial_table.mouse, mouse_id);
end

idx_keep = idx_mouse & ismember(master_trial_table.session, sesses);
T_filt = master_trial_table(idx_keep, :);

% Formatting strings for titles
if length(sesses) == 1
    sess_str = sprintf('session %d', sesses);
    sess_str_s = sprintf('S%d', sesses);
else
    sess_str = sprintf('sessions %d-%d', min(sesses), max(sesses));
    sess_str_s = sprintf('S%d-%d', min(sesses), max(sesses));
end

mouse_out_folder = fullfile(out_folder, mouse_name, [mouse_name, '_', sess_str_s]);
if ~exist(mouse_out_folder, "dir"), mkdir(mouse_out_folder); end

colors = {[0.85 0.32 0.09], [0.2 0.2 0.2], [0 0.44 0.74], [0.3 0.74 0.93]}; % Warm, Base, Cool, Cold
regions_plot = ["CB", "BG"]; % Swap order so CB is left, BG is right

%% ========================================================================
% --- FIGURE 1: VERIFICATION SNIPPETS (4x2 GRID) ---
% =========================================================================
figure('Position', [100, 100, 1200, 800], 'Color', 'w', 'Name', 'Binarization Check');

for row = 1:4
    target_temp = cond_names_str(row);
    c_rgb = colors{row};

    for col = 1:2
        target_region = regions_plot(col);

        subplot(4, 2, (row-1)*2 + col); hold on;

        % Find the FIRST valid trial in the filtered table for this Temp/Region combo
        if target_temp == "Base"
            idx_match = find((T_filt.temp == target_temp) & ~cellfun(@isempty, T_filt.pc1_raw), 1, 'first');
        else
            idx_match = find((T_filt.region == target_region) & (T_filt.temp == target_temp) & ~cellfun(@isempty, T_filt.pc1_raw), 1, 'first');
        end

        if ~isempty(idx_match)
            % Extract the data from the table
            t_vec  = T_filt.time_vec{idx_match};
            raw    = T_filt.pc1_raw{idx_match};
            smooth = T_filt.pc1_smooth{idx_match};
            bin    = T_filt.pc1_bin{idx_match};

            % Scale binary trace to visually overlay the data
            y_max = max(abs(smooth), [], 'omitnan');
            if isnan(y_max) || y_max == 0, y_max = 1; end
            bin_scaled = (bin * (y_max * 2)) - y_max;

            plot(t_vec, raw, 'Color', [0.7 0.7 0.7], 'LineWidth', 1, 'DisplayName', 'Raw PC1');
            plot(t_vec, smooth, 'k', 'LineWidth', 2, 'DisplayName', 'Smooth PC1');
            stairs(t_vec, bin_scaled, 'Color', c_rgb, 'LineWidth', 1.5, 'DisplayName', 'Binarized');
            yline(pc1_amp_threshold, '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');

            % ---> ADD TRIAL ANNOTATION <---
            annot_str = sprintf('M%d | Sess %d | Trial %d', ...
                T_filt.mouse(idx_match), T_filt.session(idx_match), T_filt.trial(idx_match));
            text(0.02, 0.95, annot_str, 'Units', 'normalized', 'FontSize', 9, ...
                'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', 'FontWeight', 'bold');

            xlim([0, max(t_vec)]);
            ylim([-y_max * 1.5, y_max * 1.5]);
        end

        set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');

        if row == 1, title(target_region, 'FontSize', 12, 'FontWeight', 'bold'); end
        if col == 1, ylabel(sprintf('%s\nPC1 Amp', target_temp), 'FontWeight', 'bold', 'Color', c_rgb); end
        if row == 4
            xlabel('Full Trial Time (s)');
        else
            set(gca, 'XTickLabel', []);
        end
        if row == 1 && col == 1, legend('Location', 'northeast', 'Box', 'off'); end
    end
end
sgtitle(sprintf('Binarization Verification | mouse: %s | %s', mouse_name, sess_str), ...
    'FontSize', 16, 'FontWeight', 'bold', 'Interpreter', 'none');

saveas(gcf, fullfile(mouse_out_folder, 'verification_macro_pc1_snippets'), 'png');

%% ========================================================================
% --- PLOTTING CONFIGURATION ---
% =========================================================================
min_duration_cutoff = 0.2; % Exclude any Up States shorter than 0.2s

% ========================================================================
% --- FIGURE 2: MACROSCOPIC HISTOGRAM DISTRIBUTIONS (2x2 GRID) ---
% =========================================================================
figure('Position', [150, 150, 1000, 800], 'Color', 'w', 'Name', 'Trial Metrics - Histograms');

% Histogram settings
hist_bw_dur = 0.25;  % Bin width for durations (seconds)
hist_bw_dc  = 0.03;  % Bin width for duty cycle (proportion)

for col = 1:2
    target_region = regions_plot(col);
    
    % -----------------------------------------------------------------
    % ROW 1: UP STATE DURATION
    % -----------------------------------------------------------------
    subplot(2, 2, col); hold on;
    
    for c = 1:4
        target_temp = cond_names_str(c);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        % Extract cell array of durations and flatten it
        durs_cell = T_filt.up_durations(idx);
        if ~isempty(durs_cell)
            durs = vertcat(durs_cell{:});
            durs = durs(~isnan(durs));
            
            % ---> APPLY 0.2s THRESHOLD CUTOFF <---
            durs = durs(durs >= min_duration_cutoff);
            
            if length(durs) > 3
                histogram(durs, 'BinWidth', hist_bw_dur, 'Normalization', 'probability', ...
                    'FaceColor', colors{c}, 'EdgeColor', 'none', 'FaceAlpha', 0.4, ...
                    'DisplayName', char(target_temp));
            end
        end
    end
    
    title(sprintf('%s - Up State Duration', target_region), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Continuous PC1 Up State (s)');
    if col == 1, ylabel('Probability'); end
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    xlim([0, 10]); % Focus on 0 to 10 second states
    if col == 1, legend('Location', 'northeast', 'Box', 'off'); end
    
    % -----------------------------------------------------------------
    % ROW 2: DUTY CYCLE
    % -----------------------------------------------------------------
    subplot(2, 2, col + 2); hold on;
    
    for c = 1:4
        target_temp = cond_names_str(c);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        dcs = T_filt.duty_cycle(idx);
        dcs = dcs(~isnan(dcs));
        
        if length(dcs) > 3
            histogram(dcs, 'BinWidth', hist_bw_dc, 'Normalization', 'probability', ...
                'FaceColor', colors{c}, 'EdgeColor', 'none', 'FaceAlpha', 0.4, ...
                'DisplayName', char(target_temp));
        end
    end
    
    title(sprintf('%s - Duty Cycle', target_region), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Duty Cycle (Proportion of Trial > 0)');
    if col == 1, ylabel('Probability'); end
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    xlim([0, 1]); 
end

sgtitle(sprintf('Pooled Trial-Level PC1 Dynamics | mouse: %s | %s', mouse_name, sess_str), ...
    'FontSize', 14, 'FontWeight', 'bold', 'Interpreter', 'none');

saveas(gcf, fullfile(mouse_out_folder, 'pooled_macro_pc1_histograms'), 'png');


%% ========================================================================
% --- FIGURE 3: MACROSCOPIC KDE DISTRIBUTIONS (2x2 GRID) ---
% =========================================================================
figure('Position', [200, 200, 1000, 800], 'Color', 'w', 'Name', 'Trial Metrics - KDE');

% KDE bandwidth controls
kde_bw_dur = 0.15;  % For durations (seconds)
kde_bw_dc  = 0.25; % For duty cycle (proportion)

for col = 1:2
    target_region = regions_plot(col);
    
    % -----------------------------------------------------------------
    % ROW 1: UP STATE DURATION
    % -----------------------------------------------------------------
    subplot(2, 2, col); hold on;
    
    for c = 1:4
        target_temp = cond_names_str(c);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        % Extract cell array of durations and flatten it
        durs_cell = T_filt.up_durations(idx);
        if ~isempty(durs_cell)
            durs = vertcat(durs_cell{:});
            durs = durs(~isnan(durs));
            
            % ---> APPLY 0.2s THRESHOLD CUTOFF <---
            durs = durs(durs >= min_duration_cutoff);
            
            if length(durs) > 3
                [f, xi] = ksdensity(durs, 'Support', 'positive', 'Bandwidth', kde_bw_dur);
                patch([xi(1), xi, xi(end)], [0, f, 0], colors{c}, 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(xi, f, 'Color', colors{c}, 'LineWidth', 2.5, 'DisplayName', char(target_temp));
            end
        end
    end
    
    title(sprintf('%s - Up State Duration', target_region), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Continuous PC1 Up State (s)');
    if col == 1, ylabel('Probability Density'); end
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    xlim([0, 10]); % Focus on 0 to 10 second states
    if col == 1, legend('Location', 'northeast', 'Box', 'off'); end
    
% -----------------------------------------------------------------
    % ROW 2: DUTY CYCLE
    % -----------------------------------------------------------------
    subplot(2, 2, col + 2); hold on;
    
    for c = 1:4
        target_temp = cond_names_str(c);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        dcs = T_filt.duty_cycle(idx);
        dcs = dcs(~isnan(dcs));
        
        % ---> THE EXTREMES FILTER <---
        % Remove trials where the mouse was active for less than 1% 
        % or more than 99% of the trial. This completely eliminates 
        % the massive artificial boundary spikes in the KDE.
        dcs = dcs(dcs > 0.05 & dcs < 0.95); 
        
        if length(dcs) > 3
            [f, xi] = ksdensity(dcs, 'Support', [0, 1], 'Bandwidth', kde_bw_dc);
            patch([xi(1), xi, xi(end)], [0, f, 0], colors{c}, 'FaceAlpha', 0.3, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(xi, f, 'Color', colors{c}, 'LineWidth', 2.5, 'DisplayName', char(target_temp));
        end
    end
    
    title(sprintf('%s - Duty Cycle', target_region), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('Duty Cycle (Proportion of Trial > 0)');
    if col == 1, ylabel('Probability Density'); end
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    xlim([0, 1]);
end

sgtitle(sprintf('Pooled Trial-Level PC1 Dynamics (KDE) | mouse: %s | %s', mouse_name, sess_str), ...
    'FontSize', 14, 'FontWeight', 'bold', 'Interpreter', 'none');

saveas(gcf, fullfile(mouse_out_folder, 'pooled_macro_pc1_kde'), 'png');