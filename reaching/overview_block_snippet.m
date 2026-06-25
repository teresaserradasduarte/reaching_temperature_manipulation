%% ========================================================================
% --- MACROSCOPIC FULL-TRIAL ANALYSIS: FIXED TIME WINDOWS & ANNOTATIONS ---
% =========================================================================
clear; close all; clc;

%% -------------------------------------------------------------------------
% 1. SETUP AND LOAD DATA
% -------------------------------------------------------------------------
raw_folder = 'Z:\shared-paton\teremon\behavior_data';
mat_folder = 'Z:\shared-paton\teremon\TeremonGo\analysed_data\var_files';
out_folder = 'Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files';

group = '20260404_WatchesGroup';
animals = {...
    'Casio',...
    'AudemarsPiguet',...
    'Hublot',...
    'FredericConstant',...
    'PatekPhillipe',...
    'Tissot'};
animal_idx = 6;
mouse = sprintf('%i_%s',animal_idx,animals{animal_idx});

sess_idx = 6;
sess_type = 'TM';
sess = sprintf('%s%i',sess_type,sess_idx);


data_path = fullfile(mat_folder, group, mouse, sess, 'session_reaching_data_paw.mat');
log_path  = fullfile(mat_folder, group, mouse, sess, 'log_behavior.mat');

disp('Loading Step 1 trial data and Log timestamps...');
load(data_path, 'trials', 'session');
load(log_path, 'BG_base', 'BG_warm', 'BG_cool', 'BG_cold', ...
               'CB_base', 'CB_warm', 'CB_cool', 'CB_cold', 'behavior');

% Save data output
save_path = fullfile(out_folder, group, mouse, sess, 'overview_blocks');
if ~exist(save_path,"dir"), mkdir(save_path); end

frame_rate = session.video.frame_rate;
time_step  = 1 / frame_rate;
trial_start_times = trials.sync.timestamp_delivered; 

%% -------------------------------------------------------------------------
% ---> CONFIGURATION: TIME WINDOW & EXCLUSIONS <---
target_time_window = 30; % Plot exactly 20 seconds of behavior per condition
global_trials_to_exclude = 10; % Globally skip the first N trials of the entire session
start_trial_idx = 1;  % "Slider": Skip N trials *within* the specific block

smooth_window = round(frame_rate * 0.10); % 100ms Gaussian smoothing for Speed/Vel
target_frames = round(target_time_window * frame_rate);

cond_names = ["Warm", "Base", "Cool", "Cold"];
colors     = {[0.85 0.32 0.09], [0.2 0.2 0.2], [0 0.44 0.74], [0.3 0.74 0.93]}; % Red, Gray, Blue, Cyan
metrics    = {'X', 'Y', 'Z', 'speed', 'dist', 'vel', 'PC1', 'PC2'};

regions_data(1).name = "BG";
regions_data(1).blocks = {BG_warm, BG_base, BG_cool, BG_cold};

regions_data(2).name = "CB";
regions_data(2).blocks = {CB_warm, CB_base, CB_cool, CB_cold};

%% -------------------------------------------------------------------------
% DATA EXTRACTION & PROCESSING
% -------------------------------------------------------------------------
all_plot_data = struct();
ref_water_pos = []; 

for r_idx = 1:2
    reg_blocks = regions_data(r_idx).blocks;
    all_xyz_for_pca = []; 
    
    for c = 1:4
        cond_ts = reg_blocks{c}.timstamps;
        c_trials = [];
        
        if ~isempty(cond_ts)
            for b_idx = 1:size(cond_ts, 1)
                t_start = cond_ts(b_idx, 1);
                t_end   = cond_ts(b_idx, 2);
                
                valid_trials = find(trial_start_times > t_start & trial_start_times < t_end);
                
                % ---> GLOBALLY EXCLUDE THE FIRST N TRIALS <---
                valid_trials(valid_trials <= global_trials_to_exclude) = []; 
                
                c_trials = [c_trials; valid_trials];
            end
        end
        
        % Apply the "Slider" (skip initial trials within this specific block)
        if length(c_trials) >= start_trial_idx
            c_trials = c_trials(start_trial_idx:end);
        else
            c_trials = []; % Not enough trials to reach the start index
        end
        
        % Initialize continuous arrays
        concat_X = []; concat_Y = []; concat_Z = [];
        concat_speed = []; concat_dist = []; concat_vel = [];
        concat_time = [];
        trial_starts = []; trial_ids = [];
        current_time = 0;
        
        trials_X = {}; trials_Y = {}; trials_Z = {};
        t_idx = 1;
        
        % Loop through trials until we hit the exact target_frames limit
        while length(concat_X) < target_frames && t_idx <= length(c_trials)
            t = c_trials(t_idx);
            siz = trials.size_trial(t);
            
            % Raw extraction for smoothing
            X = squeeze(trials.ppDom_paw(1:siz, 1, t));
            Y = squeeze(trials.ppDom_paw(1:siz, 2, t));
            Z = squeeze(trials.ppDom_paw(1:siz, 3, t));
            
            spd_X = squeeze(trials.speed_DomPaw(1:siz, 1, t));
            spd_Y = squeeze(trials.speed_DomPaw(1:siz, 2, t));
            spd_Z = squeeze(trials.speed_DomPaw(1:siz, 3, t));
            total_speed = sqrt(spd_X.^2 + spd_Y.^2 + spd_Z.^2);
            
            W_x = nanmedian(squeeze(trials.water(1:siz, 1, t)));
            W_y = nanmedian(squeeze(trials.water(1:siz, 2, t)));
            W_z = nanmedian(squeeze(trials.water(1:siz, 3, t)));
            dist_to_water = sqrt((X - W_x).^2 + (Y - W_y).^2 + (Z - W_z).^2);
            vel_to_water = [0; diff(dist_to_water)] * frame_rate;
            
            if isempty(ref_water_pos)
                ref_water_pos = [W_x, W_y, W_z];
            end
            
            % Smooth on the full trial BEFORE truncating
            smooth_speed = smoothdata(total_speed, 'gaussian', smooth_window);
            smooth_vel   = smoothdata(vel_to_water, 'gaussian', smooth_window);
            
            % --- Time Cap Truncation ---
            frames_needed = target_frames - length(concat_X);
            if siz > frames_needed
                siz = frames_needed; 
                X = X(1:siz); Y = Y(1:siz); Z = Z(1:siz);
                smooth_speed = smooth_speed(1:siz);
                dist_to_water = dist_to_water(1:siz);
                smooth_vel = smooth_vel(1:siz);
            end
            
            trials_X{t_idx} = X; trials_Y{t_idx} = Y; trials_Z{t_idx} = Z;
            
            % Record the start time and trial ID for annotations
            trial_starts = [trial_starts; current_time];
            trial_ids    = [trial_ids; t];
            
            % Stitch Together
            t_vec = current_time + (0:(siz-1))' * time_step;
            concat_time  = [concat_time; t_vec];
            concat_X     = [concat_X; X];
            concat_Y     = [concat_Y; Y];
            concat_Z     = [concat_Z; Z];
            concat_speed = [concat_speed; smooth_speed];
            concat_dist  = [concat_dist; dist_to_water];
            concat_vel   = [concat_vel; smooth_vel];
            
            current_time = t_vec(end) + time_step; 
            t_idx = t_idx + 1;
        end
        
        all_plot_data(r_idx, c).time  = concat_time;
        all_plot_data(r_idx, c).X     = concat_X;
        all_plot_data(r_idx, c).Y     = concat_Y;
        all_plot_data(r_idx, c).Z     = concat_Z;
        all_plot_data(r_idx, c).speed = concat_speed;
        all_plot_data(r_idx, c).dist  = concat_dist;
        all_plot_data(r_idx, c).vel   = concat_vel;
        
        all_plot_data(r_idx, c).trials_X = trials_X;
        all_plot_data(r_idx, c).trials_Y = trials_Y;
        all_plot_data(r_idx, c).trials_Z = trials_Z;
        
        % Store tracking info for annotations
        all_plot_data(r_idx, c).trial_starts = trial_starts;
        all_plot_data(r_idx, c).trial_ids    = trial_ids;
        
        all_xyz_for_pca = [all_xyz_for_pca; concat_X, concat_Y, concat_Z];
    end
    
    % --- Run Global PCA for this Region ---
    if ~isempty(all_xyz_for_pca)
        [coeff, ~, ~, ~, explained] = pca(all_xyz_for_pca, 'Rows', 'complete');
        mu = mean(all_xyz_for_pca, 1, 'omitnan');
        
        for c = 1:4
            all_plot_data(r_idx, c).explained = explained;
            if ~isempty(all_plot_data(r_idx, c).X)
                xyz = [all_plot_data(r_idx, c).X, all_plot_data(r_idx, c).Y, all_plot_data(r_idx, c).Z];
                centered_xyz = xyz - mu;
                all_plot_data(r_idx, c).PC1 = centered_xyz * coeff(:, 1);
                all_plot_data(r_idx, c).PC2 = centered_xyz * coeff(:, 2);
            end
        end
    end
end


%% ========================================================================
% --- FIGURE 1: FULL-TRIAL 3D WANDERING TRAJECTORY (BG vs CB) ---
% =========================================================================
figure('WindowStyle', 'docked', 'Name', '3D Trajectory', 'Color', 'w'); 

for r_idx = 1:2
    subplot(1, 2, r_idx); hold on;
    target_region = regions_data(r_idx).name;
    
    for c = 1:length(cond_names)
        % Skip if condition is empty for this region
        if isempty(all_plot_data(r_idx, c).trials_X), continue; end
        
        for t_idx = 1:length(all_plot_data(r_idx, c).trials_X)
            X = all_plot_data(r_idx, c).trials_X{t_idx};
            Y = all_plot_data(r_idx, c).trials_Y{t_idx};
            Z = all_plot_data(r_idx, c).trials_Z{t_idx};
            
            if t_idx == 1
                plot3(X, Y, Z, 'Color', [colors{c}, 0.6], 'LineWidth', 1.5, 'DisplayName', char(cond_names(c)));
            else
                plot3(X, Y, Z, 'Color', [colors{c}, 0.6], 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    
    if ~isempty(ref_water_pos)
        plot3(ref_water_pos(1), ref_water_pos(2), ref_water_pos(3), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 10, 'DisplayName', 'Water Port');
    end
    
    title(sprintf('Region: %s', target_region), 'FontSize', 12, 'FontWeight', 'bold');
    xlabel('X (px)'); ylabel('Y (px)'); zlabel('Z (px)');
    view(-45, 30); grid on;
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    
    % Only add the legend to the first subplot to save space
    if r_idx == 1
        legend('Location', 'best', 'Box', 'off');
    end
end

sgtitle(sprintf('Full-Trial 3D Trajectory Space | %s | %s', mouse, sess), 'FontSize', 12, 'Interpreter', 'none', 'FontWeight', 'bold');
saveas(gcf,fullfile(save_path,'3d_traj'),'png');
saveas(gcf, fullfile(save_path, sprintf('3d_traj_startIdx%d', start_trial_idx)), 'png');


%% ========================================================================
% --- FIGURE 2: BASELINE ONLY STRIP CHART (8x1 GRID) ---
% =========================================================================
figure('WindowStyle', 'docked', 'Name', 'Baseline Only', 'Color', 'w');

base_data = all_plot_data(1, 2);
explained = base_data.explained;
y_labels = {'X (px)', 'Y (px)', 'Z (px)', 'Speed (px/s)', 'Dist (px)', 'Vel (px/s)', ...
            sprintf('PC1 (%.1f%%)', explained(1)), sprintf('PC2 (%.1f%%)', explained(2))};

for m_idx = 1:8
    ax = subplot(8, 1, m_idx); hold on;
    m_name = metrics{m_idx};
    
    plot(base_data.time, base_data.(m_name), 'k', 'LineWidth', 1.2);
    
    if strcmp(m_name, 'vel')
        yline(0, '-', 'Color', [0.8 0.8 0.8], 'LineWidth', 1);
    end
    
    % Add vertical lines and annotations for trial starts
    for b = 1:length(base_data.trial_starts)
        if m_idx == 1
            xline(base_data.trial_starts(b), ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, ...
                  'Label', sprintf(' T%d', base_data.trial_ids(b)), 'LabelOrientation', 'horizontal', ...
                  'LabelVerticalAlignment', 'top', 'HandleVisibility', 'off', 'FontSize', 9, 'Color', [0.4 0.4 0.4]);
        else
            xline(base_data.trial_starts(b), ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, 'HandleVisibility', 'off');
        end
    end
    
    ylabel(y_labels{m_idx}, 'FontWeight', 'bold');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    xlim([0 target_time_window]);
    
    if m_idx == 8
        xlabel('Continuous Trial Time (sec)');
    else
        set(gca, 'XTickLabel', []);
    end
end
sgtitle(sprintf('Continuous Macroscopic Traces: BASELINE ONLY | Start Index: %d | %s | %s', start_trial_idx, mouse, sess), 'FontSize', 12, 'FontWeight', 'bold', 'Interpreter', 'none');
saveas(gcf, fullfile(save_path, sprintf('baseline_startIdx%d', start_trial_idx)), 'png');



%% ========================================================================
% --- FIGURES 3 & 4: BG AND CB STRIP CHARTS (8x4 GRIDS) ---
% =========================================================================
for r_idx = 1:2
    target_region = regions_data(r_idx).name;
    
    % Safety check in case a region is entirely empty
    if isempty(all_plot_data(r_idx, 1).explained), continue; end
    
    explained = all_plot_data(r_idx, 1).explained; 
    y_labels = {'X (px)', 'Y (px)', 'Z (px)', 'Speed (px/s)', 'Dist (px)', 'Vel (px/s)', ...
                sprintf('PC1 (%.1f%%)', explained(1)), sprintf('PC2 (%.1f%%)', explained(2))};
    
    % --- Shared Y-Limits ---
    y_lims = cell(8, 1);
    for m = 1:8
        m_name = metrics{m};
        min_y = inf; max_y = -inf;
        for c = 1:4
            val = all_plot_data(r_idx, c).(m_name);
            if ~isempty(val)
                min_y = min(min_y, min(val));
                max_y = max(max_y, max(val));
            end
        end
        if isinf(min_y), min_y = 0; max_y = 1; end
        r = max_y - min_y;
        y_lims{m} = [min_y - 0.05*r, max_y + 0.05*r];
    end

    % --- Draw Figure ---
    figure('WindowStyle', 'docked', 'Name', sprintf('%s Strip Charts', target_region), 'Color', 'w');
    
    for row = 1:8
        m_name = metrics{row};
        
        for col = 1:4
            ax = subplot(8, 4, (row-1)*4 + col); hold on;
            
            t_vec = all_plot_data(r_idx, col).time;
            y_vec = all_plot_data(r_idx, col).(m_name);
            t_starts = all_plot_data(r_idx, col).trial_starts;
            t_ids    = all_plot_data(r_idx, col).trial_ids;
            
            if ~isempty(t_vec)
                plot(t_vec, y_vec, 'k', 'LineWidth', 1.0);
            end
            
            if strcmp(m_name, 'vel')
                yline(0, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5);
            end
            
            % Add vertical lines and annotations for trial starts
            for b = 1:length(t_starts)
                if row == 1
                    xline(t_starts(b), ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, ...
                          'Label', sprintf(' T%d', t_ids(b)), 'LabelOrientation', 'horizontal', ...
                          'LabelVerticalAlignment', 'top', 'HandleVisibility', 'off', 'FontSize', 8, 'Color', colors{col});
                else
                    xline(t_starts(b), ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 1.5, 'HandleVisibility', 'off');
                end
            end
            
            xlim([0 target_time_window]);
            ylim(y_lims{row});
            set(gca, 'TickDir', 'out', 'LineWidth', 1.2, 'box', 'off');
            
            if row == 1
                title(cond_names(col), 'FontSize', 14, 'FontWeight', 'bold', 'Color', colors{col});
            end
            
            if col == 1
                ylabel(y_labels{row}, 'FontWeight', 'bold');
            else
                set(gca, 'YTickLabel', []);
            end
            
            if row == 8
                xlabel('Continuous Time (sec)');
            else
                set(gca, 'XTickLabel', []);
            end
        end
    end
sgtitle(sprintf('Continuous Strip Charts | Region: %s | Start Index: %d | %s | %s', target_region, start_trial_idx, mouse, sess), 'FontSize', 12, 'FontWeight', 'bold', 'Interpreter', 'none');    
saveas(gcf, fullfile(save_path, sprintf('overview_%s_startIdx%d', target_region, start_trial_idx)), 'png');
end
