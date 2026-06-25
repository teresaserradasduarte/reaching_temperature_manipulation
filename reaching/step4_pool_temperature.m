%% Pool reaching
clear; close all; clc

%% Load data
%raw_folder = 'G:\Shared drives\PatonLab\Learning Lab Team Folder Dropbox\Data\TeremonGo';

% group = '20260201_CheeseGroup';
% animals = {...
%     'Feta',...
%     'Brie',...
%     'Manchego',...
%     'Gruyere',...
%     'Flamengo'};
group = '20260404_WatchesGroup';
animals = {...
    'Casio',...
    'AudemarsPiguet',...
    'Hublot',...
    'FredericConstant',...
    'PatekPhillipe',...
    'Tissot'};

mat_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\var_files',group);
out_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files',group,'group','reaching');
mat_save = fullfile(mat_folder,'group');
if ~exist(out_folder, "dir"), mkdir(out_folder); end
if ~exist(mat_save, "dir"), mkdir(mat_save); end

n_mice = length(animals);
n_sess = 10;
sess_type = 'TM';

norm_type = 3;
if norm_type==1
    norm_name='origin_water';
elseif norm_type==3
    norm_name='origin_zero_mm';
end


%% Create table
%%% Initialize an empty table
master_table = table();
cond_names_str = ["Base", "Warm", "Cool", "Cold"]; % String arrays are great for tables

% ---> FORCE A CONSTANT ALIGNED TIME AXIS FOR TABLE CONSISTENCY <---
% Window: [-0.15 to 0.2] sec. At 400fps, this is exactly 141 frames.
% This prevents vertcat crashes even if files have different lengths or missing data.
master_t_aligned = linspace(-0.15, 0.2, 141); 

% 2. Load Data and Build Table
for m = 1:n_mice
    mouse_this = sprintf('%i_%s', m, animals{m});

    for s = 1:n_sess
        session_this = sprintf('%s%i',sess_type, s);
        data_reach_pth = fullfile(mat_folder, mouse_this, session_this, strcat('temperature_analysis_',norm_name,'.mat'));

        if exist(data_reach_pth, 'file')
            load(data_reach_pth);

            % Grab global variables on the first pass
            if isempty(master_table)
                t_reach = t_reach;
                bg_colors = fig.bg_colors;
                cb_colors = fig.cb_colors;
            end

            num_reaches = size(distance_mm, 2);

            % --- 1. Translate Masks into Table Labels ---
            region = repmat("None", num_reaches, 1);
            temp   = repmat("None", num_reaches, 1);

            for i = 1:4
                % Force row vectors
                bg_idx = bg_masks{i}(:)';
                cb_idx = cb_masks{i}(:)';

                region(bg_idx) = "BG";
                temp(bg_idx)   = cond_names_str(i);

                region(cb_idx) = "CB";
                temp(cb_idx)   = cond_names_str(i);
            end

            % --- 2. Safely Reshape Kinematics to [Reaches x Time] ---
            % Vectors
            tortuos       = tortuosity(:);
            cat_reaches   = cat_reach(:);
            suc_reaches   = suc_reach(:);
            hit_reaches   = hit_reach(:);
            trial_reaches = trial_reach(:);
            
            % Safe extraction for dur_reaches (in case it's missing)
            if exist('dur_reaches', 'var')
                dur_reaches = dur_reaches(:);
            else
                dur_reaches = nan(num_reaches, 1); 
            end
            
            mouse         = repmat(m, num_reaches, 1);
            session       = repmat(s, num_reaches, 1);

            % 2D Matrices [Time x Reaches] -> [Reaches x Time]
            eucDist      = distance_mm';
            velocityDist = velocity_mm_pad';
            distTrav     = dist_travelled';
            totalSpd     = total_spd';

            % 3D Matrices [Time x 3 x Reaches] -> [Reaches x Time]
            posX = squeeze(pos_xyz(:, :, 1))';
            posY = squeeze(pos_xyz(:, :, 2))';
            posZ = squeeze(pos_xyz(:, :, 3))';

            spdX = squeeze(spd_xyz(:, :, 1))';
            spdY = squeeze(spd_xyz(:, :, 2))';
            spdZ = squeeze(spd_xyz(:, :, 3))';
            
            % ---> ALIGNED KINEMATICS WITH BULLETPROOF FALLBACK <---
            if exist('plot_data_aligned', 'var') && exist('t_reach_aligned', 'var') && num_reaches > 0
                % Interpolate the data to perfectly match our fixed 141-frame master axis
                a_posX     = interp1(t_reach_aligned, plot_data_aligned{1, 1}, master_t_aligned, 'linear', NaN)';
                a_spdX     = interp1(t_reach_aligned, plot_data_aligned{1, 2}, master_t_aligned, 'linear', NaN)';
                a_posY     = interp1(t_reach_aligned, plot_data_aligned{2, 1}, master_t_aligned, 'linear', NaN)';
                a_spdY     = interp1(t_reach_aligned, plot_data_aligned{2, 2}, master_t_aligned, 'linear', NaN)';
                a_posZ     = interp1(t_reach_aligned, plot_data_aligned{3, 1}, master_t_aligned, 'linear', NaN)';
                a_spdZ     = interp1(t_reach_aligned, plot_data_aligned{3, 2}, master_t_aligned, 'linear', NaN)';
                a_distTrav = interp1(t_reach_aligned, plot_data_aligned{4, 1}, master_t_aligned, 'linear', NaN)';
                a_totalSpd = interp1(t_reach_aligned, plot_data_aligned{4, 2}, master_t_aligned, 'linear', NaN)';
            else
                % Missing data fallback: Fill with NaNs of exactly length 141
                a_posX = nan(num_reaches, 141); 
                a_spdX = a_posX; a_posY = a_posX; a_spdY = a_posX; 
                a_posZ = a_posX; a_spdZ = a_posX; a_distTrav = a_posX; a_totalSpd = a_posX;
            end

            % --- 3. Construct Session Table and Append ---
            T_sess_tmp = table(mouse, session, region, temp, ...
                tortuos, cat_reaches, suc_reaches, hit_reaches, ...
                dur_reaches, trial_reaches, ...
                eucDist, velocityDist, distTrav, totalSpd, ...
                posX, posY, posZ, spdX, spdY, spdZ, ...
                a_posX, a_spdX, a_posY, a_spdY, a_posZ, a_spdZ, a_distTrav, a_totalSpd); 

            % Remove non-porpuseful reaches
            idx_keep_sess = ismember(T_sess_tmp.hit_reaches, ~isnan(hit_reaches));
            T_sess = T_sess_tmp(idx_keep_sess,:);

            master_table = [master_table; T_sess];
        end
    end
end

% Set the global aligned variable for your downstream plots
t_reach_aligned = master_t_aligned; 

% Save
%save(fullfile(mat_save,['polled_reaching_temp_',norm_name,'.mat']),'master_table', 't_reach', 't_reach_aligned', 'bg_colors', 'cb_colors')

%% ========================================================================
% --- 3. USER SELECTION: FILTER THE TABLE ---
% =========================================================================
close all

% Mouse
mouse_id = 1;
if length(mouse_id)==1
mouse_name = animals{mouse_id};
else
    mouse_name = 'all_pooled';
end

% Sessions, reach slection
sesses = 1:5;
s_name_short = 'S';
cats = 1;
%cats = [1,2];

% Define your rules simply:
idx_keep = ismember(master_table.mouse, mouse_id) & ... % Which mice?
    ismember(master_table.session, sesses) & ... % Which sessions?
    ismember(master_table.cat_reaches, cats);               % Which categories? (e.g. 1, or [1,2])

% Create your filtered working table
T_filt = master_table(idx_keep, :);

if sum(cats) == 1
    tmp_cat = '_resting_reach';
elseif sum(cats) == 3
    tmp_cat = '_resting_and_lifted_reach';
end

% ---------------------------------------------
% 1. Format the Categories for the Title
if isequal(cats, 1)
    reach_str = 'resting reaches';
elseif isequal(cats, [1, 2]) || isequal(cats, [2, 1])
    reach_str = 'resting & lifted reaches';
else
    reach_str = sprintf('cat %s reaches', strjoin(string(cats), ','));
end

% 2. Format the Sessions for the Title
if length(sesses) == 1
    sess_str = sprintf('session %d', sesses);
elseif isequal(diff(sesses), ones(1, length(sesses)-1)) % If they are consecutive (e.g., 1:4)
    sess_str = sprintf('sessions %d-%d', min(sesses), max(sesses));
    sess_str_s = sprintf('%s%d-%d',s_name_short, min(sesses), max(sesses));
else % If they are jumping around (e.g., [1, 3, 5])
    sess_str = sprintf('sessions %s', strjoin(string(sesses), ','));
end

% Create folder
mouse_out_folder = fullfile(out_folder,mouse_name, [mouse_name,sess_str_s]);
if ~exist(mouse_out_folder, "dir")
    mkdir(mouse_out_folder); 
end



%% ========================================================================
% --- PLOT: KINEMATICS (MAX EXTENSION ALIGNED) - 4x4 GRID ---
% =========================================================================
figure('Position', [2000, 50, 1600, 950], 'Color', 'w');

% Mapping grid: Rows (X, Y, Z, Dist), Columns (BG Pos, BG Spd, CB Pos, CB Spd)
plot_vars = {
    'posX',     'spdX',     'posX',     'spdX';
    'posY',     'spdY',     'posY',     'spdY';
    'posZ',     'spdZ',     'posZ',     'spdZ';
    'distTrav', 'totalSpd', 'distTrav', 'totalSpd'
};

y_labels = {
    'X (mm)',    'X Spd (mm/s)',     'X (mm)',    'X Spd (mm/s)';
    'Y (mm)',    'Y Spd (mm/s)',     'Y (mm)',    'Y Spd (mm/s)';
    'Z (mm)',    'Z Spd (mm/s)',     'Z (mm)',    'Z Spd (mm/s)';
    'Dist (mm)', 'Total Spd (mm/s)', 'Dist (mm)', 'Total Spd (mm/s)'
};

col_regions = ["BG", "BG", "CB", "CB"];
col_titles  = {'BG: Position', 'BG: Speed', 'CB: Position', 'CB: Speed'};

% Set plotting window
start_time = -.35;
stop_time  = 0.15;
interst_win = t_reach >= start_time & t_reach <= stop_time;
t_plot      = reshape(t_reach(interst_win), 1, []);

for row = 1:4
    for col = 1:4
        subplot(4, 4, (row-1)*4 + col); hold on;
        
        target_region = col_regions(col);
        target_var    = plot_vars{row, col};
        n_text = {};
        
        for i = 1:4
            target_temp = cond_names_str(i);
            
            % Filter logic with shared baseline
            if target_temp == "Base"
                idx = (T_filt.temp == target_temp);
            else
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end
            
            if any(idx) && ismember(target_var, T_filt.Properties.VariableNames)
                % Extract [Reaches x Time], take Mean & SEM
                data_matrix = T_filt.(target_var)(idx, interst_win);
                
                curve = mean(data_matrix, 1, 'omitnan');
                num_r = sum(idx);
                sem_curve = std(data_matrix, 0, 1, 'omitnan') ./ sqrt(num_r);
                
                if col <= 2, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
                
                % Format for filling
                c_plot = reshape(curve, 1, []);
                s_plot = reshape(sem_curve, 1, []);
                
                % Plot SEM Area first (Drop NaNs to prevent breaking polygons)
                X_fill = [t_plot, fliplr(t_plot)];
                Y_fill = [c_plot + s_plot, fliplr(c_plot - s_plot)];
                valid_fill = ~isnan(Y_fill);
                
                if any(valid_fill)
                    fill(X_fill(valid_fill), Y_fill(valid_fill), c_rgb, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                end
                
                % Plot Mean line on top
                plot(t_plot, c_plot, 'Color', c_rgb, 'LineWidth', 2, 'DisplayName', char(target_temp));
                
                n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
            end
        end
        
        % Formatting
        ylabel(y_labels{row, col});
        xlim([start_time, stop_time]);
        set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
        
        % Titles & X-labels
        if row == 1
            title(col_titles{col}, 'Interpreter', 'none');
        end
        if row == 4
            xlabel('Time from Max Ext (sec)');
        end
        
        % Reference lines
        xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off', 'LineWidth', 1.5);
        xline(-0.1, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
        
        % Legends & Sample Sizes
        if row == 1 && (col == 1 || col == 3)
            legend('Location', 'best', 'Box', 'off');
        end
        if row == 1 && (col == 2 || col == 4) && ~isempty(n_text)
            text(0.98, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        end
    end
end

custom_title = sprintf('Kinematics to Max Ext (Mean ± SEM) | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle({custom_title, ''}, 'FontSize', 14, 'Interpreter', 'none');
saveas(gcf, fullfile(mouse_out_folder, strcat('kinematics_4x4_maxExt', tmp_cat)), 'png');

%% ========================================================================
% --- PLOT: KINEMATICS (MOVEMENT START ALIGNED) - 4x4 GRID ---
% =========================================================================
figure('Position', [2050, 50, 1600, 950], 'Color', 'w');

% Mapping grid for ALIGNED variables
a_plot_vars = {
    'a_posX',     'a_spdX',     'a_posX',     'a_spdX';
    'a_posY',     'a_spdY',     'a_posY',     'a_spdY';
    'a_posZ',     'a_spdZ',     'a_posZ',     'a_spdZ';
    'a_distTrav', 'a_totalSpd', 'a_distTrav', 'a_totalSpd'
};

% Set plotting window for start-aligned
start_time_a = -0.15;
stop_time_a  = 0.2;
interst_win_a = t_reach_aligned >= start_time_a & t_reach_aligned <= stop_time_a;
t_plot_a      = reshape(t_reach_aligned(interst_win_a), 1, []);

for row = 1:4
    for col = 1:4
        subplot(4, 4, (row-1)*4 + col); hold on;
        
        target_region = col_regions(col);
        target_var    = a_plot_vars{row, col};
        n_text = {};
        
        for i = 1:4
            target_temp = cond_names_str(i);
            
            if target_temp == "Base"
                idx = (T_filt.temp == target_temp);
            else
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end
            
            if any(idx) && ismember(target_var, T_filt.Properties.VariableNames)
                % Extract [Reaches x Time], take Mean & SEM
                data_matrix = T_filt.(target_var)(idx, interst_win_a);
                
                curve = mean(data_matrix, 1, 'omitnan');
                num_r = sum(idx);
                sem_curve = std(data_matrix, 0, 1, 'omitnan') ./ sqrt(num_r);
                
                if col <= 2, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
                
                % Format for filling
                c_plot = reshape(curve, 1, []);
                s_plot = reshape(sem_curve, 1, []);
                
                % Plot SEM Area first (Drop NaNs)
                X_fill = [t_plot_a, fliplr(t_plot_a)];
                Y_fill = [c_plot + s_plot, fliplr(c_plot - s_plot)];
                valid_fill = ~isnan(Y_fill);
                
                if any(valid_fill)
                    fill(X_fill(valid_fill), Y_fill(valid_fill), c_rgb, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                end
                
                % Plot Mean line on top
                plot(t_plot_a, c_plot, 'Color', c_rgb, 'LineWidth', 2, 'DisplayName', char(target_temp));
                
                n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
            end
        end
        
        % Formatting
        ylabel(y_labels{row, col});
        xlim([start_time_a, stop_time_a]);
        set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
        
        % Titles & X-labels
        if row == 1
            title(sprintf('%s (Start-Aligned)', col_titles{col}), 'Interpreter', 'none');
        end
        if row == 4
            xlabel('Time from Mov Start (sec)');
        end
        
        % Reference line for movement start
        xline(0, '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off', 'LineWidth', 1.5); 
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
        
        % Legends & Sample Sizes
        if row == 1 && (col == 1 || col == 3)
            legend('Location', 'best', 'Box', 'off');
        end
        if row == 1 && (col == 2 || col == 4) && ~isempty(n_text)
            text(0.98, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        end
    end
end

custom_title_a = sprintf('Kinematics to Mov Start (Mean ± SEM) | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle({custom_title_a, ''}, 'FontSize', 14, 'Interpreter', 'none');
saveas(gcf, fullfile(mouse_out_folder, strcat('kinematics_4x4_movStart', '_', tmp_cat)), 'png');


%% ========================================================================
% --- PLOT 1: DISTANCE & VELOCITY (TABLE VERSION) ---
% =========================================================================
figure('Position', [2234 175 1362 700], 'Color', 'w');
axeOpt = fig.axeOpt;
% Map the table columns we want to plot
plot_vars = {'eucDist', 'velocityDist'};
y_labels  = {'Euclidean Dist (mm)', 'Velocity (mm/bin)'};
regions   = ["BG", "CB"];
start_time = -.3;
stop_time = 0.25;
interst_win = t_reach>start_time & t_reach<stop_time;
for row = 1:2
    for col = 1:2
        subplot(2, 2, (row-1)*2 + col); hold on;

        target_region = regions(col);
        n_text = {};

        for i = 1:4
            target_temp = cond_names_str(i);

            % 1. Find rows matching this exact Condition and Region
            if target_temp == "Base"
                % Grab ALL Base reaches since they were shared and overwritten
                idx = (T_filt.temp == target_temp);
            else
                % Normal strict filtering for Warm/Cool/Cold
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end

            if any(idx)
                % 2. Extract the data for these rows and calculate mean
                data_matrix = T_filt.(plot_vars{row})(idx, :);
                curve = median(data_matrix, 1, 'omitnan');

                % 3. Plot
                if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end

                plot(t_reach(interst_win), curve(interst_win), 'Color', c_rgb, 'LineWidth', 2, 'DisplayName', char(target_temp));

                num_r = sum(idx);
                n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
            end
        end

        % ---> ANNOTATION ON ALL PLOTS (Bottom Left) <---


        xlim([start_time, stop_time]);
        set(gca, 'TickDir', 'out');
        if col == 1, ylabel(y_labels{row}); end

        title(sprintf('%s: %s', target_region, plot_vars{row}), 'Interpreter', 'none');

        if row == 2
            xlabel('Time (sec)');
        end

        xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
   

        % ---> LEGEND ON BOTTOM RIGHT (southeast) <---
        if row == 1
            legend('Location', 'southeast', 'Box', 'off');
            if ~isempty(n_text)
                text(0.02, 0.7, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                    'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
            end
        end
    end
end
custom_title = sprintf('Distance to water & velocity | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(mouse_out_folder,strcat('EucDistVel',tmp_cat)),'png');


%% ========================================================================
% --- PLOT: DISTANCE TRAVELLED & TOTAL SPEED (TABLE VERSION) ---
% =========================================================================
figure('Position', [2234 175 1362 700], 'Color', 'w');

% Map the new table columns we want to plot!
plot_vars = {'distTrav', 'totalSpd'};
y_labels  = {'Distance Travelled (mm)', 'Total 3D Speed (mm/s)'};
regions   = ["BG", "CB"];

%start_time = -.4;
%stop_time = 0.15;
interst_win = t_reach > start_time & t_reach < stop_time;

for row = 1:2
    for col = 1:2
        subplot(2, 2, (row-1)*2 + col); hold on;

        target_region = regions(col);
        n_text = {};

        for i = 1:4
            target_temp = cond_names_str(i);

            % 1. Find rows matching this exact Condition and Region
            if target_temp == "Base"
                % Grab ALL Base reaches since they were shared and overwritten
                idx = (T_filt.temp == target_temp);
            else
                % Normal strict filtering for Warm/Cool/Cold
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end

            if any(idx)
                % 2. Extract the data for these rows and calculate mean
                data_matrix = T_filt.(plot_vars{row})(idx, :);
                curve = mean(data_matrix, 1, 'omitnan');

                % 3. Plot
                if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end

                plot(t_reach(interst_win), curve(interst_win), 'Color', c_rgb, 'LineWidth', 2, 'DisplayName', char(target_temp));

                num_r = sum(idx);
                n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
            end
        end

        % ---> ANNOTATION ON ALL PLOTS (Bottom Left) <---
        if row == 1
            legend('Location', 'southeast', 'Box', 'off');
            if ~isempty(n_text)
                text(0.02, 0.7, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                    'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
            end
        end

        xlim([start_time, stop_time]);
        set(gca, 'TickDir', 'out');
        if col == 1, ylabel(y_labels{row}); end

        title(sprintf('%s: %s', target_region, plot_vars{row}), 'Interpreter', 'none');

        if row == 2
            xlabel('Time (sec)');
        end

        xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

    end
end
custom_title = sprintf('Distance travelled & total speed | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(mouse_out_folder,strcat('DistSpeed',tmp_cat)),'png');


%% ========================================================================
% --- PLOT: VELOCITY DISTANCE (TOP) & TOTAL SPEED (BOTTOM) ---
% =========================================================================
figure('Position', [2234 175 1362 700], 'Color', 'w'); 
% Map the table columns for the Top (row 1) and Bottom (row 2)
plot_vars  = {'velocityDist', 'totalSpd'};
y_labels   = {'Velocity (mm/bin)', 'Total 3D Speed (mm/s)'};
row_titles = {'Velocity towards water', 'Total speed'}; % <--- NEW: Custom titles per row
regions    = ["BG", "CB"];
interst_win = t_reach > start_time & t_reach < stop_time;

for row = 1:2
    for col = 1:2
        subplot(2, 2, (row-1)*2 + col); hold on;
        
        target_region = regions(col);
        n_text = {}; 
        
        for i = 1:4
            target_temp = cond_names_str(i);
            
            % 1. Find rows matching this exact Condition and Region
            if target_temp == "Base"
                % Grab ALL Base reaches since they were shared and overwritten
                idx = (T_filt.temp == target_temp);
            else
                % Normal strict filtering for Warm/Cool/Cold
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end
            
            if any(idx)
                % 2. Extract the data for these rows and calculate mean
                data_matrix = T_filt.(plot_vars{row})(idx, :); 
                curve = mean(data_matrix, 1, 'omitnan');
                
                % ---> NEW: Calculate SEM <---
                num_r = sum(idx);
                std_curve = std(data_matrix, 0, 1, 'omitnan'); 
                sem_curve = std_curve ./ sqrt(num_r);
                
                % 3. Plot
                if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
                
                % ---> NEW: Setup Data for Fill (Force row vectors to prevent errors) <---
                t_plot     = reshape(t_reach(interst_win), 1, []);
                curve_plot = reshape(curve(interst_win), 1, []);
                sem_plot   = reshape(sem_curve(interst_win), 1, []);
                
                % Generate outline of the shaded polygon
                X_fill = [t_plot, fliplr(t_plot)];
                Y_fill = [curve_plot + sem_plot, fliplr(curve_plot - sem_plot)];
                
                % Plot the shaded SEM area FIRST so it sits behind the line
                fill(X_fill, Y_fill, c_rgb, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                
                % Plot the solid mean line ON TOP
                plot(t_plot, curve_plot, 'Color', c_rgb, 'LineWidth', 2, 'DisplayName', char(target_temp));
                
                n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
            end
        end
        
        % ---> ANNOTATION ONLY ON BOTTOM ROW (Row 2), NORTHEAST <---
        if row == 2 && ~isempty(n_text)
            text(0.98, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        end
        
        xlim([start_time, stop_time]);
        set(gca, 'TickDir', 'out');
        if col == 1, ylabel(y_labels{row}); end
        
        % ---> UPDATED TITLE LOGIC <---
        title(sprintf('%s: %s', target_region, row_titles{row}), 'Interpreter', 'none'); 
        
        if row == 2
            xlabel('Time (sec)'); 
        end
        
        xline(0, '--', 'Color', [0.8 0.8 0.8], 'HandleVisibility', 'off');
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
        
        % ---> LEGEND ONLY ON TOP ROW (Row 1), SOUTHEAST <---
        if row == 1
            legend('Location', 'northeast', 'Box', 'off'); 
        end
    end
end
custom_title = sprintf('velocity toward water & total speed | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);

saveas(gcf,fullfile(mouse_out_folder,strcat('velocity_and_speed',tmp_cat)),'png');
%print(gcf, fullfile(out_folder, ['velocity_and_speed',tmp_m,'_',tmp_cat,'.pdf']), '-dpdf', '-painters');

%% ========================================================================
% --- FIGURE: DURATION BOXPLOTS & DISTRIBUTIONS (2x2 GRID) ---
% =========================================================================
figure('Position', [2500, 50, 900, 600], 'Color', 'w');

% Plot configurations
custom_lims_dur   = [0.03, 0.4]; % Shared limits for Boxplot Y-axis and KDE X-axis
plot_order    = [2, 1, 3, 4];  % Warm, Base, Cool, Cold
kde_bandwidth = 0.02;
regions       = ["BG", "CB"];

for col = 1:2
    target_region = regions(col);
    
    % ---------------------------------------------------------------------
    % TOP ROW: BOXPLOTS & SCATTER
    % ---------------------------------------------------------------------
    subplot(2, 2, col); hold on;
    
    bp_data = nan(height(T_filt), 4);
    n_text = {};
    
    for plot_idx = 1:4
        i = plot_order(plot_idx); 
        target_temp = cond_names_str(i);
        
        % Filter rows (Shared Baseline fix)
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        % Extract data (assuming you added dur_reaches to master_table)
        y_data = T_filt.dur_reaches(idx); 
        y_data = y_data(~isnan(y_data));
        
        if ~isempty(y_data)
            bp_data(1:length(y_data), plot_idx) = y_data(:);
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            % Scatter
            x_jittered = plot_idx + (rand(1, length(y_data)) - 0.5) * 0.3;
            scatter(x_jittered, y_data, 35, c_rgb, 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 0.8, 'HandleVisibility', 'off');
                
            n_text{end+1} = sprintf('%s: n = %d', target_temp, length(y_data));
        end
    end
    
    % Draw Light Gray Boxplots
    reordered_labels = cond_names_str(plot_order);
    boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
        'Widths', 0.5, 'Labels', cellstr(reordered_labels));
        
    set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
    
    ylabel('Duration (sec)'); 
    title(sprintf('%s: Reach Duration', target_region), 'Interpreter', 'none');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10, 'box', 'off');
    
    ylim(custom_lims_dur);
    
    if ~isempty(n_text)
        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
    end
    
    % ---------------------------------------------------------------------
    % BOTTOM ROW: DURATION DISTRIBUTIONS (KDE)
    % ---------------------------------------------------------------------
    subplot(2, 2, col + 2); hold on;
    
    for plot_idx = 1:4
        i = plot_order(plot_idx); 
        target_temp = cond_names_str(i);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        y_data = T_filt.dur_reaches(idx);
        y_data = y_data(~isnan(y_data));
        
        if length(y_data) > 3 % ksdensity needs at least a few points
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            [f, xi] = ksdensity(y_data, 'Bandwidth', kde_bandwidth);
            
            % Close polygon for shaded fill
            X_fill = [xi(1), xi, xi(end)];
            Y_fill = [0, f, 0];
            
            patch(X_fill, Y_fill, c_rgb, 'FaceAlpha', 0.15, ...
                'EdgeColor', 'none', 'HandleVisibility', 'off');
            
            plot(xi, f, 'Color', c_rgb, 'LineWidth', 2, ...
                'DisplayName', char(target_temp));
        end
    end
    
    xlabel('Duration (sec)'); 
    ylabel('Probability Density'); 
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10, 'box', 'off');
    
    xlim(custom_lims_dur);
    ylim_vals = ylim;
    ylim([0, ylim_vals(2) * 1.1]); % 10% breathing room on top
    
    if col == 1
        legend('Location', 'northwest', 'Box', 'off');
    end
end

% Title and Save (Using the cell array spacer trick to prevent overlap)
custom_title = sprintf('Reach Duration | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle({custom_title, ''}, 'FontSize', 12, 'Interpreter', 'none');

saveas(gcf, fullfile(mouse_out_folder, strcat('reach_duration_combined', tmp_cat)), 'png');



%% ========================================================================
% --- PLOT: 3D REACH TRAJECTORIES & PROJECTIONS (TABLE LOGIC) ---
% =========================================================================
figure('Position', [2500, 150, 1200, 600], 'Color', 'w');

% Styling Variables
mean_r_lw = 3;            
mean_p_lw = 2;            
trial_lw  = 0.5;          
transp    = 0.05;         
transp_mean_proj = 0.8;   
spacing_factor = 0.6; 
padding_factor = 0.3; 
regions = ["BG", "CB"];

for col = 1:2
    subplot(1, 2, col); hold on;
    
    target_region = regions(col);
    if col == 1
        title_str = 'BG: Pooled 3D Mean Kinematics';
    else
        title_str = 'CB: Pooled 3D Mean Kinematics';
    end
    
    % ---------------------------------------------------------------------
    % STEP 1: Plot the Main 3D Means
    % ---------------------------------------------------------------------
    for i = 1:4
        target_temp = cond_names_str(i);
        
        % 1. Filter rows (with Shared Baseline fix!)
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        if any(idx)
            % ---> MATCHED TO YOUR TABLE COLUMNS: posX, posY, posZ <---
            m_x = mean(T_filt.posX(idx, :), 1, 'omitnan');
            m_y = mean(T_filt.posY(idx, :), 1, 'omitnan');
            m_z = mean(T_filt.posZ(idx, :), 1, 'omitnan');
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            plot3(m_x, m_y, m_z, 'Color', c_rgb, 'LineWidth', mean_r_lw, 'DisplayName', char(target_temp));
        end
    end
    
    %plot3(0, 0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 6, 'DisplayName', 'Origin');
    
    % ---------------------------------------------------------------------
    % STEP 2: Format View & Grab Data Limits
    % ---------------------------------------------------------------------
    view(-53, 25);
    set(gca, 'plotboxaspectratio', [1,1,1], 'ticklength', [1,1]*.025, ...
        'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
    xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
    axis image; 
    grid on;
    
    xL = get(gca, 'XLim');
    yL = get(gca, 'YLim');
    zL = get(gca, 'ZLim');
    
    % Expand Planes AND Add Safety Padding
    x_range = xL(2) - xL(1);
    y_range = yL(2) - yL(1);
    z_range = zL(2) - zL(1);
    
    wall_y_pos  = yL(2) + (spacing_factor * y_range); 
    floor_z_pos = zL(1) - (spacing_factor * z_range); 
    
    xlim([xL(1) - (padding_factor * x_range), xL(2) + (padding_factor * x_range)]);
    ylim([yL(1) - (padding_factor * y_range), wall_y_pos]);
    zlim([floor_z_pos, zL(2) + (padding_factor * z_range)]); 
    
    % ---------------------------------------------------------------------
    % STEP 3: Plot Projections
    % ---------------------------------------------------------------------
    for i = 1:4
        target_temp = cond_names_str(i);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        if any(idx)
            % ---> MATCHED TO YOUR TABLE COLUMNS: posX, posY, posZ <---
            trials_x = T_filt.posX(idx, :)';
            trials_y = T_filt.posY(idx, :)';
            trials_z = T_filt.posZ(idx, :)';
            
            m_x = mean(trials_x, 2, 'omitnan');
            m_y = mean(trials_y, 2, 'omitnan');
            m_z = mean(trials_z, 2, 'omitnan');
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            oneMat_m = ones(size(m_x)); 
            
            % % --- INDIVIDUAL PROJECTIONS ---
            % plot3(trials_x, ones(size(trials_x)) .* wall_y_pos, trials_z, ...
            %     '-', 'Color', [c_rgb, transp], 'LineWidth', trial_lw, 'HandleVisibility', 'off');
            % plot3(trials_x, trials_y, ones(size(trials_z)) .* floor_z_pos, ...
            %     '-', 'Color', [c_rgb, transp], 'LineWidth', trial_lw, 'HandleVisibility', 'off');
            % 
            % --- MEAN PROJECTIONS ---
            plot3(m_x, oneMat_m .* wall_y_pos, m_z, ...
                '-', 'Color', [c_rgb, transp_mean_proj], 'LineWidth', mean_p_lw, 'HandleVisibility', 'off');
            plot3(m_x, m_y, oneMat_m .* floor_z_pos, ...
                '-', 'Color', [c_rgb, transp_mean_proj], 'LineWidth', mean_p_lw, 'HandleVisibility', 'off');
        end
    end
    
    title(title_str);
    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
    if col == 1, legend('Location', 'best', 'Box', 'off'); end
end

custom_title = sprintf('3D trajectories | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(mouse_out_folder,strcat('3d_trajectories','_',tmp_cat)),'png');


%%
% =========================================================================
% --- 3d plots ---
% =========================================================================
plot_3d_falg = false;
if plot_3d_falg
    regions = ["BG", "CB"];
    g_min_x = inf; g_max_x = -inf;
    g_min_y = inf; g_max_y = -inf;
    g_min_z = inf; g_max_z = -inf;

    for col = 1:2
        target_region = regions(col);
        for i = 1:4
            target_temp = cond_names_str(i);

            if target_temp == "Base"
                idx = (T_filt.temp == target_temp);
            else
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end

            if any(idx)
                m_x = mean(T_filt.posX(idx, :), 1, 'omitnan');
                m_y = mean(T_filt.posY(idx, :), 1, 'omitnan');
                m_z = mean(T_filt.posZ(idx, :), 1, 'omitnan');

                g_min_x = min(g_min_x, min(m_x)); g_max_x = max(g_max_x, max(m_x));
                g_min_y = min(g_min_y, min(m_y)); g_max_y = max(g_max_y, max(m_y));
                g_min_z = min(g_min_z, min(m_z)); g_max_z = max(g_max_z, max(m_z));
            end
        end
    end

    % Add 10% padding so trajectories don't touch the edges
    pad = 0.1;
    rx = g_max_x - g_min_x; if rx == 0, rx = 1; end
    ry = g_max_y - g_min_y; if ry == 0, ry = 1; end
    rz = g_max_z - g_min_z; if rz == 0, rz = 1; end

    shared_xlim = [g_min_x - pad*rx, g_max_x + pad*rx];
    shared_ylim = [g_min_y - pad*ry, g_max_y + pad*ry];
    shared_zlim = [g_min_z - pad*rz, g_max_z + pad*rz];

    % =========================================================================
    % --- PLOT: 3D REACH TRAJECTORIES (ROTATING, SEPARATE FIGURES) ---
    % =========================================================================

    % Styling Variables
    mean_r_lw = 3;
    fps = 0.1;

    for col = 1:2
        % Set up region-specific variables
        target_region = regions(col);
        if col == 1
            region_colors = bg_colors;
            region_name   = 'BG';
        else
            region_colors = cb_colors;
            region_name   = 'CB';
        end

        % Create a perfectly square figure for a single 3D plot
        figure('Position', [2550, 188, 600, 600], 'Color', 'w'); hold on;

        % ---------------------------------------------------------------------
        % STEP 1: Plot the Main 3D Means (No SEM)
        % ---------------------------------------------------------------------
        for i = 1:4
            target_temp = cond_names_str(i);

            % Filter rows (with Shared Baseline fix)
            if target_temp == "Base"
                idx = (T_filt.temp == target_temp);
            else
                idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end

            if any(idx)
                % Extract means
                m_x = mean(T_filt.posX(idx, :), 1, 'omitnan');
                m_y = mean(T_filt.posY(idx, :), 1, 'omitnan');
                m_z = mean(T_filt.posZ(idx, :), 1, 'omitnan');

                % Plot solid mean trajectory only
                plot3(m_x, m_y, m_z, 'Color', region_colors{i}, 'LineWidth', mean_r_lw);
            end
        end

        % ---------------------------------------------------------------------
        % STEP 2: Format View & Apply Shared Limits
        % ---------------------------------------------------------------------
        view(3); % Standard starting 3D view

        % Apply the exact same global limits to both regions
        xlim(shared_xlim);
        ylim(shared_ylim);
        zlim(shared_zlim);

        % Ensure data aspect ratio is 1:1:1 (so X, Y, and Z units are physically equal)
        daspect([1 1 1]);

        set(gca, 'plotboxaspectratio', [1,1,1], 'ticklength', [1,1]*.025, ...
            'linewidth', 1.5, 'fontsize', 12, 'tickdir', 'out', 'box', 'off');

        xlabel('x (mm)'); ylabel('y (mm)'); zlabel('z (mm)');
        grid off; % Turned off grid for cleaner rotation

        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end

        % Bring figure to front before rotating
        shg;

        % ---------------------------------------------------------------------
        % STEP 3: Execute Rotation & Save
        % ---------------------------------------------------------------------
        % Create a descriptive filename using all identity variables
        clean_filename = sprintf('rotating_3D_%s_%s_%s_%s_%s', ...
            region_name, mouse_name, reach_str, sess_str, tmp_cat);

        % Remove any potential spaces or weird characters from the filename
        clean_filename = strrep(clean_filename, ' ', '_');

        save_path = fullfile(mouse_out_folder, clean_filename);

        % Call your custom rotation script
        rotate_and_save_3Dplot(fps, save_path);
    end
end

%%
% =========================================================================
% --- PLOT: 2D REACH TRAJECTORIES (XZ & YZ) WITH MEAN + SEM (TABLE LOGIC) -
% =========================================================================
figure('Position', [2500, 150, 1200, 800], 'Color', 'w');

% Styling Variables
mean_lw = 2.5;            
transp_sem = 0.2; % Transparency for the SEM shading
zoom_pad = 0.1;   % 10% padding for zoom
regions = ["BG", "CB"];

for col = 1:2
    target_region = regions(col);
    if col == 1
        title_prefix = 'BG';
    else
        title_prefix = 'CB';
    end
    
    % Track limits for zooming
    min_x = inf; max_x = -inf;
    min_y = inf; max_y = -inf;
    min_z_xz = inf; max_z_xz = -inf;
    min_z_yz = inf; max_z_yz = -inf;
    
    % ---------------------------------------------------------------------
    % TOP ROW: X vs Z (Subplots 1 and 2)
    % ---------------------------------------------------------------------
    subplot(2, 2, col); hold on;
    
    for i = 1:4
        target_temp = cond_names_str(i);
        
        % Filter rows (Shared Baseline fix)
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        if any(idx)
            % Extract [time x trials]
            trials_x = T_filt.posX(idx, :)';
            trials_z = T_filt.posZ(idx, :)';
            
            % Compute Mean
            m_x = mean(trials_x, 2, 'omitnan');
            m_z = mean(trials_z, 2, 'omitnan');
            
            % Compute SEM (Standard Deviation / sqrt(N valid trials))
            N_z = sum(~isnan(trials_z), 2);
            sem_z = std(trials_z, 0, 2, 'omitnan') ./ sqrt(N_z);
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            % Remove any NaNs before filling to prevent patch breaking
            valid_pts = ~isnan(m_x) & ~isnan(m_z) & ~isnan(sem_z);
            v_x = m_x(valid_pts);
            v_z = m_z(valid_pts);
            v_sem = sem_z(valid_pts);
            
            % Plot SEM Shaded Region (Vertical Variance)
            X_fill = [v_x; flipud(v_x)];
            Z_fill = [v_z + v_sem; flipud(v_z - v_sem)];
            patch(X_fill, Z_fill, c_rgb, 'FaceAlpha', transp_sem, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            
            % Plot Mean Line
            plot(v_x, v_z, 'Color', c_rgb, 'LineWidth', mean_lw, 'DisplayName', char(target_temp));
            
            % Update Zoom Limits
            min_x = min(min_x, min(v_x)); max_x = max(max_x, max(v_x));
            min_z_xz = min(min_z_xz, min(v_z)); max_z_xz = max(max_z_xz, max(v_z));
        end
    end
    
    title(sprintf('%s: X vs Z Kinematics', title_prefix));
    xlabel('x (mm)'); ylabel('z (mm)');
    set(gca, 'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
    axis equal; grid on;
    
    % Zoom axes
    if ~isinf(min_x)
        rx = max_x - min_x; rz = max_z_xz - min_z_xz;
        xlim([min_x - zoom_pad*rx, max_x + zoom_pad*rx]);
        ylim([min_z_xz - zoom_pad*rz, max_z_xz + zoom_pad*rz]);
    end
    
    if col == 1, legend('Location', 'best', 'Box', 'off'); end
    
    % ---------------------------------------------------------------------
    % BOTTOM ROW: Y vs Z (Subplots 3 and 4)
    % ---------------------------------------------------------------------
    subplot(2, 2, col + 2); hold on;
    
    for i = 1:4
        target_temp = cond_names_str(i);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        if any(idx)
            % Extract [time x trials]
            trials_y = T_filt.posY(idx, :)';
            trials_z = T_filt.posZ(idx, :)';
            
            % Compute Mean
            m_y = mean(trials_y, 2, 'omitnan');
            m_z = mean(trials_z, 2, 'omitnan');
            
            % Compute SEM
            N_z = sum(~isnan(trials_z), 2);
            sem_z = std(trials_z, 0, 2, 'omitnan') ./ sqrt(N_z);
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            % Remove any NaNs
            valid_pts = ~isnan(m_y) & ~isnan(m_z) & ~isnan(sem_z);
            v_y = m_y(valid_pts);
            v_z = m_z(valid_pts);
            v_sem = sem_z(valid_pts);
            
            % Plot SEM Shaded Region (Vertical Variance)
            Y_fill = [v_y; flipud(v_y)];
            Z_fill = [v_z + v_sem; flipud(v_z - v_sem)];
            patch(Y_fill, Z_fill, c_rgb, 'FaceAlpha', transp_sem, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            
            % Plot Mean Line
            plot(v_y, v_z, 'Color', c_rgb, 'LineWidth', mean_lw, 'HandleVisibility', 'off');
            
            % Update Zoom Limits
            min_y = min(min_y, min(v_y)); max_y = max(max_y, max(v_y));
            min_z_yz = min(min_z_yz, min(v_z)); max_z_yz = max(max_z_yz, max(v_z));
        end
    end
    
    title(sprintf('%s: Y vs Z Kinematics', title_prefix));
    xlabel('y (mm)'); ylabel('z (mm)');
    set(gca, 'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
    axis equal; grid on;
    
    % Zoom axes
    if ~isinf(min_y)
        ry = max_y - min_y; rz = max_z_yz - min_z_yz;
        xlim([min_y - zoom_pad*ry, max_y + zoom_pad*ry]);
        ylim([min_z_yz - zoom_pad*rz, max_z_yz + zoom_pad*rz]);
    end
end

% Title and Save
custom_title = sprintf('2D trajectories (Mean ± SEM) | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf, fullfile(mouse_out_folder, strcat('2d_trajectories_sem', tmp_cat)), 'png');

%%
% =========================================================================
% --- 1. PERFORM PCA ON POOLED TABLE DATA ---
% =========================================================================
% Extract the 3D matrices and transpose to [Time x Reaches] 
X = T_filt.posX'; 
Y = T_filt.posY'; 
Z = T_filt.posZ';

% Flatten into an [N x 3] matrix for the PCA solver
data_3d = [X(:), Y(:), Z(:)];

% Run PCA, ignoring NaNs to calculate coefficients AND variance explained
[coeff, ~, ~, ~, explained] = pca(data_3d, 'Rows', 'complete');

% Center the raw data
mu = mean(data_3d, 1, 'omitnan');
data_centered = data_3d - mu;

% Project the centered data onto the 1st and 2nd Principal Components
pc1_flat = data_centered * coeff(:, 1);
pc2_flat = data_centered * coeff(:, 2);

% Reshape perfectly back into [Time x Reaches]
pc1_map = reshape(pc1_flat, size(X));

pc2_map = reshape(pc2_flat, size(X));


% =========================================================================
% --- 2. PLOT: PC1 vs PC2 (1x2: BG vs CB) WITH SHARED AXES & SEM ---
% =========================================================================
figure('Position', [2500, 250, 1200, 400], 'Color', 'w'); 

% Configuration Variables
zoom_pad   = 0.1; % 10% padding around the shared means
ext_frame  = 150; % Frame corresponding to paw max extension
marker_sz  = 8;   % Size of the max extension circle
mean_lw    = 2.5;
transp_sem = 0.2; % Transparency for the SEM shading
regions    = ["BG", "CB"];

% Initialize GLOBAL min/max trackers for shared zooming
global_min_x = inf; global_max_x = -inf;
global_min_y = inf; global_max_y = -inf;

% Array to store the axes handles
ax = gobjects(1, 2); 

for col = 1:2
    ax(col) = subplot(1, 2, col); hold on;
    
    target_region = regions(col);
    if col == 1
        title_prefix  = 'BG';
    else
        title_prefix  = 'CB';
    end
    
    n_text = {}; % Initialize empty cell array for sample size annotations
    
    for i = 1:4
        target_temp = cond_names_str(i);
        
        % Filter rows (Shared Baseline fix)
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        if any(idx)
            % Extract the PC trajectories for these specific trials
            trials_pc1 = pc1_map(:, idx);
            trials_pc2 = pc2_map(:, idx);
            
            % Calculate Mean
            m_pc1 = mean(trials_pc1, 2, 'omitnan');
            m_pc2 = mean(trials_pc2, 2, 'omitnan');
            
            % Calculate SEM and N
            num_r = sum(idx);
            N_val = sum(~isnan(trials_pc2), 2);
            sem_pc2 = std(trials_pc2, 0, 2, 'omitnan') ./ sqrt(N_val);
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            % Filter NaNs for plotting to prevent polygon breaks
            valid_pts = ~isnan(m_pc1) & ~isnan(m_pc2) & ~isnan(sem_pc2);
            v_1 = m_pc1(valid_pts);
            v_2 = m_pc2(valid_pts);
            v_sem = sem_pc2(valid_pts);
            
            if ~isempty(v_1)
                % --- Plot SEM Shaded Region ---
                X_fill = [v_1; flipud(v_1)];
                Y_fill = [v_2 + v_sem; flipud(v_2 - v_sem)];
                patch(X_fill, Y_fill, c_rgb, 'FaceAlpha', transp_sem, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                
                % --- Plot Solid Mean Trajectory ---
                plot(v_1, v_2, 'Color', c_rgb, 'LineWidth', mean_lw, 'DisplayName', char(target_temp));
                    
                % Plot Max Extension Marker (Circle)
                if length(m_pc1) >= ext_frame && valid_pts(ext_frame)
                    plot(m_pc1(ext_frame), m_pc2(ext_frame), 'o', ...
                        'MarkerSize', marker_sz, 'MarkerEdgeColor', 'k', ...
                        'MarkerFaceColor', c_rgb, 'HandleVisibility', 'off');
                end
                
                % Update GLOBAL bounding box for zoom calculation
                global_min_x = min(global_min_x, min(v_1)); 
                global_max_x = max(global_max_x, max(v_1));
                global_min_y = min(global_min_y, min(v_2)); 
                global_max_y = max(global_max_y, max(v_2));
            end
            
            % Store n counts for annotation
            n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
        end
    end
    
    % Add the Sample Size Annotation (Bottom Left)
    if ~isempty(n_text)
        text(0.02, 0.02, n_text, 'Units', 'normalized', 'FontSize', 10, ...
             'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
    end
    
    % Styling
    title(sprintf('%s: Pooled PC1 vs PC2', title_prefix));
    
    % ---> UPDATED AXIS LABELS WITH VARIANCE EXPLAINED <---
    xlabel(sprintf('PC1 (%.1f%% Var)', explained(1))); 
    ylabel(sprintf('PC2 (%.1f%% Var)', explained(2)));
    
    set(gca, 'linewidth', 1.5, 'fontsize', 10, 'tickdir', 'out', 'box', 'off');
    
    %grid on;
    
    if col == 1
        legend('Location', 'northwest', 'Box', 'off'); 
    end
end

% --- APPLY SHARED LIMITS TO BOTH SUBPLOTS ---
if ~isinf(global_min_x)
    rx = global_max_x - global_min_x;
    ry = global_max_y - global_min_y;
    
    shared_xlim = [global_min_x - zoom_pad*rx, global_max_x + zoom_pad*rx];
    shared_ylim = [global_min_y - zoom_pad*ry, global_max_y + zoom_pad*ry];
    
    set(ax, 'XLim', shared_xlim, 'YLim', shared_ylim);
end


% Global Title and Save
custom_title = sprintf('PC1 vs PC2 | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(mouse_out_folder,strcat('pca_pooled_pc1_pc2',tmp_cat)),'png');

%%
%% ========================================================================
% --- DYNAMIC CALCULATION: SIGNED ORTHOGONAL BIAS (PC2) ---
% =========================================================================
% Preallocate space for the new metric
ortho_bias_pc2 = nan(height(T_filt), 1);
regions = ["BG", "CB"];

for col = 1:2
    target_region = regions(col);
    
    % 1. Get Base Mean Trajectories 
    % (Grabbing Base reaches to define the path-relative axes)
    idx_base = (T_filt.temp == "Base");
    base_mean_x = mean(T_filt.posX(idx_base, :), 1, 'omitnan')';
    base_mean_y = mean(T_filt.posY(idx_base, :), 1, 'omitnan')';
    base_mean_z = mean(T_filt.posZ(idx_base, :), 1, 'omitnan')';
    
    % 2. Run PCA on the Baseline Mean
    base_mean_3d = [base_mean_x, base_mean_y, base_mean_z];
    [coeff_base, ~, ~, ~, ~] = pca(base_mean_3d, 'Rows', 'complete');
    
    % 3. Project all reaches for this specific region onto the Base PC axes
    idx_region = (T_filt.region == target_region) | (T_filt.temp == "Base");
    reach_indices = find(idx_region);
    
    for r_idx = 1:length(reach_indices)
        r = reach_indices(r_idx);
        
        delta_x = T_filt.posX(r, :)' - base_mean_x;
        delta_y = T_filt.posY(r, :)' - base_mean_y;
        delta_z = T_filt.posZ(r, :)' - base_mean_z;
        
        proj_err = [delta_x, delta_y, delta_z] * coeff_base;
        ortho_bias_pc2(r) = mean(proj_err(:, 2), 'omitnan');
    end
end

% Add the newly calculated metric temporarily to your filtered table
T_filt.ortho_bias_pc2 = ortho_bias_pc2;

% ========================================================================
% --- FIGURE: ORTHOGONAL BIAS (PC2) BOXPLOTS & CDF (TABLE VERSION) ---
% =========================================================================
figure('Position', [2500, 50, 900, 900], 'Color', 'w');

plot_order = [2, 1, 3, 4]; % Warm, Base, Cool, Cold
pad_ratio  = 0.1;

% Calculate SHARED limits globally for the plot
all_v = T_filt.ortho_bias_pc2(~isnan(T_filt.ortho_bias_pc2));
if ~isempty(all_v)
    min_val = prctile(all_v, 1);
    max_val = prctile(all_v, 99);
    v_range = max_val - min_val; if v_range == 0, v_range = 1; end
    shared_lim = [min_val - (pad_ratio * v_range), max_val + (pad_ratio * v_range)];
else
    shared_lim = [-5, 5];
end

for col = 1:2
    target_region = regions(col);
    
    % ---------------------------------------------------------------------
    % TOP ROW: BOXPLOTS & SCATTER
    % ---------------------------------------------------------------------
    subplot(2, 2, col); hold on;
    
    bp_data = nan(height(T_filt), 4);
    n_text = {};
    
    for plot_idx = 1:4
        i = plot_order(plot_idx);
        target_temp = cond_names_str(i);
        
        % Filter rows (Shared Baseline fix)
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        y_data = T_filt.ortho_bias_pc2(idx);
        y_data = y_data(~isnan(y_data));
        
        if ~isempty(y_data)
            bp_data(1:length(y_data), plot_idx) = y_data(:);
            
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            % Plot Scatter
            x_jittered = plot_idx + (rand(1, length(y_data)) - 0.5) * 0.3;
            scatter(x_jittered, y_data, 35, c_rgb, 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 0.8, 'HandleVisibility', 'off');
                
            n_text{end+1} = sprintf('%s: n = %d', target_temp, length(y_data));
        end
    end
    
    % Plot Boxplot
    reordered_labels = cond_names_str(plot_order);
    boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
        'Widths', 0.5, 'Labels', cellstr(reordered_labels));
    set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
    
    % ---> ZERO LINE FOR BIAS <---
    yline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'HandleVisibility', 'off');
    
    ylabel('Deviation off path (mm)'); 
    
    % ---> FIX: Added empty string to push the title down slightly <---
    title({'', sprintf('%s: PC2 Bias', target_region)}, 'Interpreter', 'none');
    
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10, 'box', 'off');
    ylim(shared_lim);
    
    if ~isempty(n_text)
        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
            'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
    end
    
    % ---------------------------------------------------------------------
    % BOTTOM ROW: CUMULATIVE DISTRIBUTION FUNCTION (CDF)
    % ---------------------------------------------------------------------
    subplot(2, 2, col + 2); hold on;
    
    % ---> ZERO LINE FOR BIAS <---
    xline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'HandleVisibility', 'off');
    
    for plot_idx = 1:4
        i = plot_order(plot_idx);
        target_temp = cond_names_str(i);
        
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        y_data = T_filt.ortho_bias_pc2(idx);
        y_data = y_data(~isnan(y_data));
        
        if ~isempty(y_data)
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            [f, x] = ecdf(y_data);
            plot(x, f, 'Color', c_rgb, 'LineWidth', 2.5, ...
                'DisplayName', char(target_temp));
        end
    end
    
    xlabel('Deviation off path (mm)');
    ylabel('Cumulative Probability');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'FontSize', 10, 'box', 'off');
    grid on;
    
    xlim(shared_lim); 
    ylim([0, 1.05]);
    
    if col == 1
        legend('Location', 'southeast', 'Box', 'off');
    end
end

% ---> FIX: Added empty string at the end of the cell array to push the sgtitle up <---
custom_title = sprintf('Orthogonal Bias (PC2) | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle({custom_title, 'Deviating along the Primary Orthogonal Axis', ''}, 'FontSize', 12, 'Interpreter', 'none');

saveas(gcf, fullfile(mouse_out_folder, strcat('orthogonal_bias_pc2', tmp_cat)), 'png');

%% ========================================================================
% --- PLOT: TORTUOSITY BOXPLOTS & SCATTER (TABLE LOGIC) ---
% =========================================================================
figure('Position', [2500, 100, 900, 500], 'Color', 'w');
regions = ["BG", "CB"];

for col = 1:2
    subplot(1, 2, col); hold on;
    
    target_region = regions(col);
    n_text = {}; 
        bp_data = nan(height(T_filt), 4);
    
    % --- 1. Extract Data and Draw Custom Scatter ---
    for i = 1:4
        target_temp = cond_names_str(i);
        
        % Filter rows (with Shared Baseline fix!)
        if target_temp == "Base"
            idx = (T_filt.temp == target_temp); 
        else
            idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        % Extract tortuosity for these reaches
        y_data = T_filt.tortuos(idx);
        y_data = y_data(~isnan(y_data)); % Safety drop of any NaNs
        
        if ~isempty(y_data)
            % Populate the array for the boxplot later
            bp_data(1:length(y_data), i) = y_data(:);
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            % Add random X-jitter (+/- 0.15 around the center 'i')
            x_jittered = i + (rand(1, length(y_data)) - 0.5) * 0.3;
            % Plot colored points with white contours
            scatter(x_jittered, y_data, 35, c_rgb, 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 0.8, 'HandleVisibility', 'off');
                
            num_r = length(y_data);
            n_text{end+1} = sprintf('%s: n = %d', target_temp, num_r);
        end
    end
    
    % --- 2. Draw the Light Gray Boxplots (Underneath the scatter) ---
    boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
            'Widths', 0.5, 'Labels', cellstr(cond_names_str));
            
    % Make the boxplot outlines slightly thicker
    set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
    
    % --- 3. Annotations & Formatting ---
    if ~isempty(n_text)
        text(0.02, 0.98, n_text, 'Units', 'normalized', 'FontSize', 10, ...
             'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
    end
    
    ylabel('Tortuosity'); 
title(sprintf('%s', target_region), ...
    'Interpreter', 'none', 'Units', 'normalized', 'Position', [0.5, 0.95, 0]);
    
    set(gca, 'TickDir', 'out');
    ylim([1 2.5]); % Keeps your original axis limits
    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
end

custom_title = sprintf('Tortuosity | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(mouse_out_folder,strcat('tortuosity',tmp_cat)),'png');



%% ========================================================================
% --- 1. SETUP SPECIFIC TABLE FOR LIFTED RATIO (Cats 1 & 2) ---
% =========================================================================
idx_keep = ismember(master_table.mouse, mouse_id) & ... 
    ismember(master_table.session, sesses) & ... 
    ismember(master_table.cat_reaches, [1, 2]);               
T_filt2 = master_table(idx_keep, :);

% ========================================================================
% --- PLOT: HIT RATE, SUCCESS RATE, & LIFTED RATIO (3x2 GRID) ---
% =========================================================================
figure('Position', [2500, 70, 900, 900], 'Color', 'w');

regions    = ["BG", "CB"];
row_labels = {'Hit Rate', 'Success Rate', 'Lifted Ratio'};

% ---> SET THE CUSTOM PLOTTING ORDER (Warm, Base, Cool, Cold) <---
plot_order = [2, 1, 3, 4];

% Find unique Mouse + Session combinations for both tables
unique_sess_perf  = unique(T_filt(:, {'mouse', 'session'}));
n_sess_perf       = height(unique_sess_perf);

unique_sess_ratio = unique(T_filt2(:, {'mouse', 'session'}));
n_sess_ratio      = height(unique_sess_ratio);

for row = 1:3
    for col = 1:2
        subplot(3, 2, (row-1)*2 + col); hold on;
        
        target_region = regions(col);
        n_text = {}; 
        
        % Switch tables and total sessions based on which row we are plotting
        if row < 3
            curr_T = T_filt;
            curr_u_sess = unique_sess_perf;
            n_sess = n_sess_perf;
        else
            curr_T = T_filt2;
            curr_u_sess = unique_sess_ratio;
            n_sess = n_sess_ratio;
        end
        
        % Preallocate array for the boxplot
        bp_data = nan(n_sess, 4);
        
        for p_idx = 1:4
            i = plot_order(p_idx); % Map to actual condition
            target_temp = cond_names_str(i);
            
            % Create condition-wide filter
            if target_temp == "Base"
                cond_idx = (curr_T.temp == target_temp);
            else
                cond_idx = (curr_T.region == target_region) & (curr_T.temp == target_temp);
            end
            
            % --- 1. Get TOTAL Counts for the Text Annotation ---
            if row == 1 % Hit Rate
                valid_mask = cond_idx & ~isnan(curr_T.hit_reaches);
                total_reaches = sum(valid_mask);
                total_count = sum(curr_T.hit_reaches(valid_mask) == 1);
                annot_label = 'hits';
                
            elseif row == 2 % Success Rate
                valid_mask = cond_idx & (curr_T.hit_reaches == 1);
                total_reaches = sum(valid_mask);
                total_count = sum(curr_T.suc_reaches(valid_mask) == 1);
                annot_label = 'succ';
                
            else % Lifted Ratio
                total_resting = sum(curr_T.cat_reaches(cond_idx) == 1);
                total_lifted  = sum(curr_T.cat_reaches(cond_idx) == 2);
            end
            
            % --- 2. Calculate Rates per Session ---
            for s_idx = 1:n_sess
                curr_m = curr_u_sess.mouse(s_idx);
                curr_s = curr_u_sess.session(s_idx);
                sess_idx = cond_idx & (curr_T.mouse == curr_m) & (curr_T.session == curr_s);
                
                if row == 1 % Hit Rate
                    s_mask = sess_idx & ~isnan(curr_T.hit_reaches);
                    if sum(s_mask) > 0
                        bp_data(s_idx, p_idx) = sum(curr_T.hit_reaches(s_mask) == 1) / sum(s_mask); 
                    end
                elseif row == 2 % Success Rate
                    s_mask = sess_idx & (curr_T.hit_reaches == 1);
                    if sum(s_mask) > 0
                        bp_data(s_idx, p_idx) = sum(curr_T.suc_reaches(s_mask) == 1) / sum(s_mask); 
                    end
                else % Ratio Lifted
                    num_lifted  = sum(curr_T.cat_reaches(sess_idx) == 2);
                    num_resting = sum(curr_T.cat_reaches(sess_idx) == 1);
                    if num_resting > 0
                        bp_data(s_idx, p_idx) = num_lifted / (num_resting + num_lifted);
                    elseif num_lifted > 0
                        bp_data(s_idx, p_idx) = NaN; % If there were only lifted reaches, omit
                    end
                end
            end
            
            % --- 3. Plot Valid Sessions (Scatter) ---
            y_data = bp_data(:, p_idx);
            y_data = y_data(~isnan(y_data)); 
            
            if ~isempty(y_data)
                if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
                
                x_jittered = p_idx + (rand(1, length(y_data)) - 0.5) * 0.3; 
                
                scatter(x_jittered, y_data, 50, c_rgb, 'filled', ...
                    'MarkerEdgeColor', 'w', 'LineWidth', 1, 'HandleVisibility', 'off');
                    
                % Append text annotation
                if row < 3
                    n_text{end+1} = sprintf('%s: %d/%d %s', target_temp, total_count, total_reaches, annot_label);
                else
                    n_text{end+1} = sprintf('%s: %d Rest, %d Lift', target_temp, total_resting, total_lifted);
                end
            end
        end
        
        % --- 4. Draw the Light Gray Boxplots ---
        boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
                'Widths', 0.5, 'Labels', cellstr(cond_names_str(plot_order)));
                
        set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
        
        % --- 5. Annotations & Formatting ---
        % ---> NEW: Physically squeeze the axes to make room for outside text <---
        ax = gca;
        pos = ax.Position; 
        
        if ~isempty(n_text)
            if col == 1 
                % Shift BG plots slightly to the right, shrink width
                pos(1) = pos(1) + 0.08; 
                pos(3) = pos(3) - 0.08; 
                text(-0.25, 0.5, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                     'VerticalAlignment', 'middle', 'HorizontalAlignment', 'right');
            else 
                % Keep CB plots anchored on the left, shrink width to open right margin
                pos(3) = pos(3) - 0.08; 
                text(1.05, 0.5, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                     'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');
            end
        end
        ax.Position = pos; % Apply the squeezed layout
        
        % Y-Limits
        if row == 1
            ylim([0, 1.05]);
        elseif row == 2
            ylim([0.45, 1.05]);
        else
            yline(1, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
            ylabel('Ratio (Lifted / Lift+Rest)');
            ylim([0, 1.05]);
        end
        
        if row < 3
            ylabel(row_labels{row}); 
        end
        
        % Add padding string '' to title to prevent overlapping with row above it
        title({'', sprintf('%s: %s', target_region, row_labels{row})}, 'Interpreter', 'none');
        
        set(gca, 'TickDir', 'out');
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
    end
end

% Custom dynamic title & Save
sgtitle({sprintf('Performance & Lifted Ratio | %s | %s', mouse_name, sess_str), ''}, ...
    'FontSize', 12, 'Interpreter', 'none');

saveas(gcf, fullfile(mouse_out_folder, strcat('performance_and_ratio', tmp_cat)), 'png');



%% ========================================================================
% --- SUMMARY FIGURE: MIRRORED 2x6 GRID (BG Left, CB Right) ---
% =========================================================================
% Layout (Widths):
% Row 1: PCA BG(2) | Bias BG(1) || Bias CB(1) | PCA CB(2)
% Row 2: Spd BG(2) | Dur BG(1)  || Dur CB(1)  | Spd CB(2)
% -------------------------------------------------------------------------
% 1. SETUP SHARED LIMITS & VARIABLES
% -------------------------------------------------------------------------
% A. RESTORE T_FILT (Undo any accidental overwrites!)
idx_keep_orig = ismember(master_table.mouse, mouse_id) & ...
    ismember(master_table.session, sesses) & ...
    ismember(master_table.cat_reaches, cats); 
T_filt = master_table(idx_keep_orig, :);
% B. Re-attach Orthogonal Bias 
ortho_bias_pc2 = nan(height(T_filt), 1);
regions = ["BG", "CB"];
for col = 1:2
    target_region = regions(col);
    idx_base = (T_filt.temp == "Base");
    b_x = mean(T_filt.posX(idx_base, :), 1, 'omitnan')';
    b_y = mean(T_filt.posY(idx_base, :), 1, 'omitnan')';
    b_z = mean(T_filt.posZ(idx_base, :), 1, 'omitnan')';
    
    [coeff_base, ~, ~, ~, ~] = pca([b_x, b_y, b_z], 'Rows', 'complete');
    
    idx_region = (T_filt.region == target_region) | (T_filt.temp == "Base");
    reach_indices = find(idx_region);
    for r_idx = 1:length(reach_indices)
        r = reach_indices(r_idx);
        delta = [T_filt.posX(r, :)' - b_x, T_filt.posY(r, :)' - b_y, T_filt.posZ(r, :)' - b_z];
        proj_err = delta * coeff_base;
        ortho_bias_pc2(r) = mean(proj_err(:, 2), 'omitnan');
    end
end
T_filt.ortho_bias_pc2 = ortho_bias_pc2;
% C. Run PCA
X_pca = T_filt.posX'; Y_pca = T_filt.posY'; Z_pca = T_filt.posZ';
data_3d = [X_pca(:), Y_pca(:), Z_pca(:)];
[coeff, ~, ~, ~, explained] = pca(data_3d, 'Rows', 'complete');
data_centered = data_3d - mean(data_3d, 1, 'omitnan');
pc1_map = reshape(data_centered * coeff(:, 1), size(X_pca));
pc2_map = reshape(data_centered * coeff(:, 2), size(X_pca));
% D. Shared Limits and Trackers
all_v_bias = T_filt.ortho_bias_pc2(~isnan(T_filt.ortho_bias_pc2));
if ~isempty(all_v_bias)
    min_b = prctile(all_v_bias, 1); max_b = prctile(all_v_bias, 99);
    r_b = max_b - min_b; if r_b == 0, r_b = 1; end
    shared_lim_bias = [min_b - (0.1 * r_b), max_b + (0.1 * r_b)];
else
    shared_lim_bias = [-5, 5];
end
global_min_pc1 = inf; global_max_pc1 = -inf;
global_min_pc2 = inf; global_max_pc2 = -inf;
interst_win = t_reach >= start_time & t_reach <= stop_time;
ext_frame = find(t_reach >= 0, 1);
if isempty(ext_frame), ext_frame = floor(length(t_reach)/2); end
% -------------------------------------------------------------------------
% 2. DRAW FIGURE
% -------------------------------------------------------------------------
% Increased height to 850 to give the titles room to breathe
figure('Position', [2000, 100, 1800, 850], 'Color', 'w');
plot_order = [2, 1, 3, 4]; % Warm, Base, Cool, Cold
regions = ["BG", "CB"];
ax_pca = gobjects(1, 2); 
for col_reg = 1:2
    target_region = regions(col_reg);
    
    % ---> MIRRORED SUBPLOT MAPPING <---
    if col_reg == 1
        c_map       = bg_colors;
        ax_pca_idx  = [1, 2];
        ax_bias_idx = 3;
        ax_spd_idx  = [7, 8];
        ax_dur_idx  = 9;
    else
        c_map       = cb_colors;
        ax_pca_idx  = [5, 6];
        ax_bias_idx = 4;
        ax_spd_idx  = [11, 12];
        ax_dur_idx  = 10;
    end
    
    % =====================================================================
    % ROW 1: PC1 vs PC2 (Width 2)
    % =====================================================================
    ax_pca(col_reg) = subplot(2, 6, ax_pca_idx); hold on;
    n_text_pca = {};
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_filt.temp == t_temp); else, idx = (T_filt.region == target_region) & (T_filt.temp == t_temp); end
        if any(idx)
            m_pc1 = mean(pc1_map(:, idx), 2, 'omitnan');
            m_pc2 = mean(pc2_map(:, idx), 2, 'omitnan');
            sem_pc2 = std(pc2_map(:, idx), 0, 2, 'omitnan') ./ sqrt(sum(~isnan(pc2_map(:, idx)), 2));
            
            val = ~isnan(m_pc1) & ~isnan(m_pc2) & ~isnan(sem_pc2);
            v_1 = m_pc1(val); v_2 = m_pc2(val); v_s = sem_pc2(val);
            
            if ~isempty(v_1)
                patch([v_1; flipud(v_1)], [v_2 + v_s; flipud(v_2 - v_s)], c_map{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(v_1, v_2, 'Color', c_map{i}, 'LineWidth', 2.5, 'DisplayName', char(t_temp));
                if length(m_pc1) >= ext_frame && val(ext_frame)
                    plot(m_pc1(ext_frame), m_pc2(ext_frame), 'o', 'MarkerSize', 8, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', c_map{i}, 'HandleVisibility', 'off');
                end
                global_min_pc1 = min(global_min_pc1, min(v_1)); global_max_pc1 = max(global_max_pc1, max(v_1));
                global_min_pc2 = min(global_min_pc2, min(v_2)); global_max_pc2 = max(global_max_pc2, max(v_2));
            end
            n_text_pca{end+1} = sprintf('%s: n=%d', t_temp, sum(idx));
        end
    end
    title(sprintf('%s: PC1 vs PC2', target_region));
    xlabel(sprintf('PC1 (%.1f%%)', explained(1))); ylabel(sprintf('PC2 (%.1f%%)', explained(2)));
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    
    if col_reg == 1
        text(0.02, 0.05, n_text_pca, 'Units', 'normalized', 'FontSize', 9, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
    else
        text(0.98, 0.05, n_text_pca, 'Units', 'normalized', 'FontSize', 9, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
    end
    % =====================================================================
    % ROW 1: PC2 Bias (Width 1)
    % =====================================================================
    ax_bias = subplot(2, 6, ax_bias_idx); hold on;
    bp_data_bias = nan(height(T_filt), 4);
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_filt.temp == t_temp); else, idx = (T_filt.region == target_region) & (T_filt.temp == t_temp); end
        y_data = T_filt.ortho_bias_pc2(idx); y_data = y_data(~isnan(y_data));
        if ~isempty(y_data)
            bp_data_bias(1:length(y_data), p_idx) = y_data(:);
            scatter(p_idx + (rand(1, length(y_data))-0.5)*0.3, y_data, 20, c_map{i}, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
        end
    end
    boxplot(bp_data_bias, 'Colors', [0.6 0.6 0.6], 'Symbol', '', 'Widths', 0.5, 'Labels', cellstr(cond_names_str(plot_order)));
    set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
    yline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
    %title(sprintf('%s: PC2 Bias', target_region)); 
    ylabel('Mean deviation on PC2 (mm)');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); ylim(shared_lim_bias);
    
    % ---> FIX: FORCE ROW 1 HEIGHT ALIGNMENT <---
    drawnow; % Forces MATLAB to calculate the layout before we overwrite it
    pos_pca_r1 = get(ax_pca(col_reg), 'Position');
    pos_bias   = get(ax_bias, 'Position');
    set(ax_bias, 'Position', [pos_bias(1), pos_pca_r1(2), pos_bias(3), pos_pca_r1(4)]);
    % =====================================================================
    % ROW 2: Total Speed (Width 2)
    % =====================================================================
    ax_spd = subplot(2, 6, ax_spd_idx); hold on;
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_filt.temp == t_temp); else, idx = (T_filt.region == target_region) & (T_filt.temp == t_temp); end
        if any(idx)
            dat = T_filt.totalSpd(idx, interst_win);
            c = mean(dat, 1, 'omitnan'); s = std(dat, 0, 1, 'omitnan') ./ sqrt(sum(idx));
            t_p = reshape(t_reach(interst_win), 1, []); c_p = reshape(c, 1, []); s_p = reshape(s, 1, []);
            fill([t_p, fliplr(t_p)], [c_p+s_p, fliplr(c_p-s_p)], c_map{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(t_p, c_p, 'Color', c_map{i}, 'LineWidth', 2, 'DisplayName', char(t_temp));
        end
    end
    xline(0, '--', 'Color', [0.8 0.8 0.8], 'LineWidth', 1.5, 'HandleVisibility', 'off');
    title(sprintf('%s: Total Speed', target_region)); ylabel('Speed (mm/s)'); xlabel('Time (s)');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); xlim([start_time, stop_time]);
    % =====================================================================
    % ROW 2: Duration KDE (Width 1)
    % =====================================================================
    ax_dur = subplot(2, 6, ax_dur_idx); hold on;
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_filt.temp == t_temp); else, idx = (T_filt.region == target_region) & (T_filt.temp == t_temp); end
        y_data = T_filt.dur_reaches(idx); y_data = y_data(~isnan(y_data));
        if length(y_data) > 3
            [f, xi] = ksdensity(y_data, 'Bandwidth', 0.02);
            patch([xi(1), xi, xi(end)], [0, f, 0], c_map{i}, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(xi, f, 'Color', c_map{i}, 'LineWidth', 2, 'DisplayName', char(t_temp));
            
            % ---> PLOT MEDIAN LINE <---
            med_val = median(y_data);
            %xline(med_val, '--', 'Color', c_map{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        end
    end
    %title(sprintf('%s: Duration', target_region)); 
    xlabel('Duration (sec)'); ylabel('Density');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); xlim(custom_lims_dur);
    
    % ---> FIX: FORCE ROW 2 HEIGHT ALIGNMENT <---
    drawnow; 
    pos_spd_r2 = get(ax_spd, 'Position');
    pos_dur    = get(ax_dur, 'Position');
    set(ax_dur, 'Position', [pos_dur(1), pos_spd_r2(2), pos_dur(3), pos_spd_r2(4)]);
end
% --- Apply Shared Zoom for PCA ---
if ~isinf(global_min_pc1)
    zp = 0.1; rx = global_max_pc1 - global_min_pc1; ry = global_max_pc2 - global_min_pc2;
    set(ax_pca, 'XLim', [global_min_pc1 - zp*rx, global_max_pc1 + zp*rx], 'YLim', [global_min_pc2 - zp*ry, global_max_pc2 + zp*ry]);
end
% --- Global Title & Save ---
custom_title = sprintf('Summary Panel | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
% A newline \n string explicitly pushes the main title up and out of the way
sgtitle({custom_title, ''}, 'FontSize', 12, 'Interpreter', 'none');
saveas(gcf, fullfile(mouse_out_folder, strcat('summary', tmp_cat)), 'png');

%%
close all

% ========================================================================
% --- SUMMARY FIGURE: FIRST REACH OF TRIAL ONLY (Mirrored 2x6) ---
% =========================================================================

% -------------------------------------------------------------------------
% 1. FILTER FOR FIRST REACHES (Regardless of Category)
% -------------------------------------------------------------------------
% Find the exact row index of the FIRST reach for every unique trial
[~, first_reach_idx] = unique(master_table(:, {'mouse', 'session', 'trial_reaches'}), 'stable');

% Create a logical mask of just those first reaches
is_first_reach = false(height(master_table), 1);
is_first_reach(first_reach_idx) = true;

% Apply standard filters (Mouse, Session) BUT ignore 'cats'
idx_keep_first = ismember(master_table.mouse, mouse_id) & ...
                 ismember(master_table.session, sesses) & ...
                 is_first_reach;

% Create the new working table
T_first = master_table(idx_keep_first, :);

%% -------------------------------------------------------------------------
% 2. RECALCULATE METRICS FOR THIS SPECIFIC SUBSET
% -------------------------------------------------------------------------
% A. Run PCA
X_pca = T_first.posX'; Y_pca = T_first.posY'; Z_pca = T_first.posZ';
data_3d = [X_pca(:), Y_pca(:), Z_pca(:)];
[coeff, ~, ~, ~, explained] = pca(data_3d, 'Rows', 'complete');
data_centered = data_3d - mean(data_3d, 1, 'omitnan');
pc1_map = reshape(data_centered * coeff(:, 1), size(X_pca));
pc2_map = reshape(data_centered * coeff(:, 2), size(X_pca));

% B. Calculate Orthogonal Bias
ortho_bias_pc2 = nan(height(T_first), 1);
regions = ["BG", "CB"];
for col = 1:2
    target_region = regions(col);
    idx_base = (T_first.temp == "Base");
    b_x = mean(T_first.posX(idx_base, :), 1, 'omitnan')';
    b_y = mean(T_first.posY(idx_base, :), 1, 'omitnan')';
    b_z = mean(T_first.posZ(idx_base, :), 1, 'omitnan')';
    
    [coeff_base, ~, ~, ~, ~] = pca([b_x, b_y, b_z], 'Rows', 'complete');
    
    idx_region = (T_first.region == target_region) | (T_first.temp == "Base");
    reach_indices = find(idx_region);
    for r_idx = 1:length(reach_indices)
        r = reach_indices(r_idx);
        delta = [T_first.posX(r, :)' - b_x, T_first.posY(r, :)' - b_y, T_first.posZ(r, :)' - b_z];
        proj_err = delta * coeff_base;
        ortho_bias_pc2(r) = mean(proj_err(:, 2), 'omitnan');
    end
end
T_first.ortho_bias_pc2 = ortho_bias_pc2;

% C. Shared Limits and Trackers
all_v_bias = T_first.ortho_bias_pc2(~isnan(T_first.ortho_bias_pc2));
if ~isempty(all_v_bias)
    min_b = prctile(all_v_bias, 1); max_b = prctile(all_v_bias, 99);
    r_b = max_b - min_b; if r_b == 0, r_b = 1; end
    shared_lim_bias = [min_b - (0.1 * r_b), max_b + (0.1 * r_b)];
else
    shared_lim_bias = [-5, 5];
end

global_min_pc1 = inf; global_max_pc1 = -inf;
global_min_pc2 = inf; global_max_pc2 = -inf;

interst_win = t_reach >= start_time & t_reach <= stop_time;
ext_frame = find(t_reach >= 0, 1);
if isempty(ext_frame), ext_frame = floor(length(t_reach)/2); end

% -------------------------------------------------------------------------
% 3. DRAW MIRRORED FIGURE
% -------------------------------------------------------------------------
figure('Position', [2000, 100, 1800, 850], 'Color', 'w');
plot_order = [2, 1, 3, 4]; % Warm, Base, Cool, Cold
ax_pca = gobjects(1, 2); 

for col_reg = 1:2
    target_region = regions(col_reg);
    
    % ---> MIRRORED SUBPLOT MAPPING <---
    if col_reg == 1
        c_map       = bg_colors;
        ax_pca_idx  = [1, 2];
        ax_bias_idx = 3;
        ax_spd_idx  = [7, 8];
        ax_dur_idx  = 9;
    else
        c_map       = cb_colors;
        ax_pca_idx  = [5, 6];
        ax_bias_idx = 4;
        ax_spd_idx  = [11, 12];
        ax_dur_idx  = 10;
    end
    
    % =====================================================================
    % ROW 1: PC1 vs PC2 (Width 2)
    % =====================================================================
    ax_pca(col_reg) = subplot(2, 6, ax_pca_idx); hold on;
    n_text_pca = {};
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_first.temp == t_temp); else, idx = (T_first.region == target_region) & (T_first.temp == t_temp); end
        if any(idx)
            m_pc1 = mean(pc1_map(:, idx), 2, 'omitnan');
            m_pc2 = mean(pc2_map(:, idx), 2, 'omitnan');
            sem_pc2 = std(pc2_map(:, idx), 0, 2, 'omitnan') ./ sqrt(sum(~isnan(pc2_map(:, idx)), 2));
            
            val = ~isnan(m_pc1) & ~isnan(m_pc2) & ~isnan(sem_pc2);
            v_1 = m_pc1(val); v_2 = m_pc2(val); v_s = sem_pc2(val);
            
            if ~isempty(v_1)
                patch([v_1; flipud(v_1)], [v_2 + v_s; flipud(v_2 - v_s)], c_map{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(v_1, v_2, 'Color', c_map{i}, 'LineWidth', 2.5, 'DisplayName', char(t_temp));
                if length(m_pc1) >= ext_frame && val(ext_frame)
                    plot(m_pc1(ext_frame), m_pc2(ext_frame), 'o', 'MarkerSize', 8, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', c_map{i}, 'HandleVisibility', 'off');
                end
                global_min_pc1 = min(global_min_pc1, min(v_1)); global_max_pc1 = max(global_max_pc1, max(v_1));
                global_min_pc2 = min(global_min_pc2, min(v_2)); global_max_pc2 = max(global_max_pc2, max(v_2));
            end
            n_text_pca{end+1} = sprintf('%s: n=%d', t_temp, sum(idx));
        end
    end
    title(sprintf('%s: PC1 vs PC2', target_region));
    xlabel(sprintf('PC1 (%.1f%%)', explained(1))); ylabel(sprintf('PC2 (%.1f%%)', explained(2)));
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off');
    
    if col_reg == 1
        text(0.02, 0.05, n_text_pca, 'Units', 'normalized', 'FontSize', 9, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
    else
        text(0.98, 0.05, n_text_pca, 'Units', 'normalized', 'FontSize', 9, 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
    end

    % =====================================================================
    % ROW 1: PC2 Bias (Width 1)
    % =====================================================================
    ax_bias = subplot(2, 6, ax_bias_idx); hold on;
    bp_data_bias = nan(height(T_first), 4);
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_first.temp == t_temp); else, idx = (T_first.region == target_region) & (T_first.temp == t_temp); end
        y_data = T_first.ortho_bias_pc2(idx); y_data = y_data(~isnan(y_data));
        if ~isempty(y_data)
            bp_data_bias(1:length(y_data), p_idx) = y_data(:);
            scatter(p_idx + (rand(1, length(y_data))-0.5)*0.3, y_data, 20, c_map{i}, 'filled', 'MarkerEdgeColor', 'w', 'LineWidth', 0.5);
        end
    end
    boxplot(bp_data_bias, 'Colors', [0.6 0.6 0.6], 'Symbol', '', 'Widths', 0.5, 'Labels', cellstr(cond_names_str(plot_order)));
    set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
    yline(0, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
    ylabel('Mean deviation on PC2 (mm)');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); ylim(shared_lim_bias);
    
    % ---> FIX: FORCE ROW 1 HEIGHT ALIGNMENT <---
    drawnow; 
    pos_pca_r1 = get(ax_pca(col_reg), 'Position');
    pos_bias   = get(ax_bias, 'Position');
    set(ax_bias, 'Position', [pos_bias(1), pos_pca_r1(2), pos_bias(3), pos_pca_r1(4)]);

    % =====================================================================
    % ROW 2: Total Speed (Width 2)
    % =====================================================================
    ax_spd = subplot(2, 6, ax_spd_idx); hold on;
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_first.temp == t_temp); else, idx = (T_first.region == target_region) & (T_first.temp == t_temp); end
        if any(idx)
            dat = T_first.totalSpd(idx, interst_win);
            c = mean(dat, 1, 'omitnan'); s = std(dat, 0, 1, 'omitnan') ./ sqrt(sum(idx));
            t_p = reshape(t_reach(interst_win), 1, []); c_p = reshape(c, 1, []); s_p = reshape(s, 1, []);
            fill([t_p, fliplr(t_p)], [c_p+s_p, fliplr(c_p-s_p)], c_map{i}, 'FaceAlpha', 0.2, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(t_p, c_p, 'Color', c_map{i}, 'LineWidth', 2, 'DisplayName', char(t_temp));
        end
    end
    xline(0, '--', 'Color', [0.8 0.8 0.8], 'LineWidth', 1.5, 'HandleVisibility', 'off');
    title(sprintf('%s: Total Speed', target_region)); ylabel('Speed (mm/s)'); xlabel('Time (s)');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); xlim([start_time, stop_time]);

    % =====================================================================
    % ROW 2: Duration KDE (Width 1)
    % =====================================================================
    ax_dur = subplot(2, 6, ax_dur_idx); hold on;
    for p_idx = 1:4
        i = plot_order(p_idx); t_temp = cond_names_str(i);
        if t_temp == "Base", idx = (T_first.temp == t_temp); else, idx = (T_first.region == target_region) & (T_first.temp == t_temp); end
        y_data = T_first.dur_reaches(idx); y_data = y_data(~isnan(y_data));
        if length(y_data) > 3
            [f, xi] = ksdensity(y_data, 'Bandwidth', 0.02);
            patch([xi(1), xi, xi(end)], [0, f, 0], c_map{i}, 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
            plot(xi, f, 'Color', c_map{i}, 'LineWidth', 2, 'DisplayName', char(t_temp));
            
            % PLOT MEDIAN LINE 
            med_val = median(y_data);
            xline(med_val, '--', 'Color', c_map{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        end
    end
    xlabel('Duration (sec)'); ylabel('Density');
    set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); xlim(custom_lims_dur);
    
    % ---> FIX: FORCE ROW 2 HEIGHT ALIGNMENT <---
    drawnow; 
    pos_spd_r2 = get(ax_spd, 'Position');
    pos_dur    = get(ax_dur, 'Position');
    set(ax_dur, 'Position', [pos_dur(1), pos_spd_r2(2), pos_dur(3), pos_spd_r2(4)]);
end

% --- Apply Shared Zoom for PCA ---
if ~isinf(global_min_pc1)
    zp = 0.1; rx = global_max_pc1 - global_min_pc1; ry = global_max_pc2 - global_min_pc2;
    set(ax_pca, 'XLim', [global_min_pc1 - zp*rx, global_max_pc1 + zp*rx], 'YLim', [global_min_pc2 - zp*ry, global_max_pc2 + zp*ry]);
end

% --- Global Title & Save ---
custom_title = sprintf('FIRST REACHES ONLY Summary | mouse: %s | %s', mouse_name, sess_str);
sgtitle({custom_title, ''}, 'FontSize', 12, 'Interpreter', 'none');
saveas(gcf, fullfile(mouse_out_folder, strcat('summary_FIRST_REACH_', tmp_cat)), 'png');

%% ========================================================================
% --- ADAPTATION FIGURE: MIRRORED 3x4 GRID (Early vs Late Reaches) ---
% =========================================================================
% Layout (Rows): Warm (Top), Cool (Middle), Cold (Bottom)
% Layout (Cols): PC Over Time BG | Duration BG || Duration CB | PC Over Time CB

% ---> EASY CONFIG VARIABLES <---
n_reach_adapt = 5; % Number of reaches to define the "Early" and "Late" windows
pc_to_plot    = 1; % Set to 1 to plot PC1 over time, or 2 to plot PC2 over time

% -------------------------------------------------------------------------
% 1. SETUP SHARED VARIABLES & RECALCULATE PCA
% -------------------------------------------------------------------------
target_temps = ["Warm", "Cool", "Cold"];
temp_c_idxs  = [2, 3, 4]; % Corresponding indices in cond_names_str and colors
regions      = ["BG", "CB"];

unique_sess = unique(T_filt(:, {'mouse', 'session'}));

start_time = -.35; stop_time = 0.15;
interst_win = t_reach >= start_time & t_reach <= stop_time;

% ---> FIX: Recalculate PCA for T_filt so sizes perfectly match <---
X_pca = T_filt.posX'; Y_pca = T_filt.posY'; Z_pca = T_filt.posZ';
data_3d = [X_pca(:), Y_pca(:), Z_pca(:)];
[coeff, ~, ~, ~, explained] = pca(data_3d, 'Rows', 'complete');
data_centered = data_3d - mean(data_3d, 1, 'omitnan');
pc1_map = reshape(data_centered * coeff(:, 1), size(X_pca));
pc2_map = reshape(data_centered * coeff(:, 2), size(X_pca));

% Create Figure
figure('Position', [2000, 50, 1600, 1000], 'Color', 'w');

% -------------------------------------------------------------------------
% 2. DRAW MIRRORED 3x4 GRID
% -------------------------------------------------------------------------
for r = 1:3
    t_name = target_temps(r);
    t_idx  = temp_c_idxs(r);
    
    for col_reg = 1:2
        target_region = regions(col_reg);
        if col_reg == 1, c_map = bg_colors; else, c_map = cb_colors; end
        
        % --- Initialize Mask Tracking for this Loop ---
        idx_early_temp = false(height(T_filt), 1);
        idx_late_temp  = false(height(T_filt), 1);
        idx_early_base = false(height(T_filt), 1);
        idx_late_base  = false(height(T_filt), 1);
        
        for s = 1:height(unique_sess)
            m_s_mask = (T_filt.mouse == unique_sess.mouse(s)) & (T_filt.session == unique_sess.session(s));
            
            % --- 1. Identify Target Temp Reaches ---
            temp_mask = m_s_mask & (T_filt.region == target_region) & (T_filt.temp == t_name);
            temp_idx = find(temp_mask);
            
            if ~isempty(temp_idx)
                % Filter Early and Late for Temp
                if length(temp_idx) >= n_reach_adapt
                    idx_early_temp(temp_idx(1:n_reach_adapt)) = true;
                    idx_late_temp(temp_idx(end-(n_reach_adapt-1):end)) = true;
                else
                    idx_early_temp(temp_idx) = true;
                    idx_late_temp(temp_idx) = true;
                end
                
                % --- 2. Identify SPECIFIC Washout Base Reaches ---
                % Find the base reaches strictly occurring AFTER this temp block
                last_temp_idx = max(temp_idx);
                base_candidates = find(m_s_mask & (T_filt.temp == "Base") & ((1:height(T_filt))' > last_temp_idx));
                
                % Block it so it doesn't accidentally grab Base reaches from a different subsequent manipulation
                next_non_base = find(m_s_mask & (T_filt.temp ~= "Base") & ((1:height(T_filt))' > last_temp_idx), 1, 'first');
                
                if ~isempty(next_non_base)
                    base_idx = base_candidates(base_candidates < next_non_base);
                else
                    base_idx = base_candidates;
                end
                
                % Filter Early and Late for Washout
                if ~isempty(base_idx)
                    if length(base_idx) >= n_reach_adapt
                        idx_early_base(base_idx(1:n_reach_adapt)) = true;
                        idx_late_base(base_idx(end-(n_reach_adapt-1):end)) = true;
                    else
                        idx_early_base(base_idx) = true;
                        idx_late_base(base_idx) = true;
                    end
                end
            end
        end
        
        % --- Calculate Total 'N' for the Legends ---
        n_e_temp = sum(idx_early_temp);
        n_l_temp = sum(idx_late_temp);
        n_e_base = sum(idx_early_base);
        n_l_base = sum(idx_late_base);

        % State plotting mappings (Chronological Order)
        states = {
            sprintf('Early %s (n=%d)', t_name, n_e_temp), ...
            sprintf('Late %s (n=%d)', t_name, n_l_temp), ...
            sprintf('Early Washout (n=%d)', n_e_base), ...
            sprintf('Late Washout (n=%d)', n_l_base)
        };
        
        state_masks  = {idx_early_temp, idx_late_temp, idx_early_base, idx_late_base};
        state_colors = {c_map{t_idx}, c_map{t_idx}, c_map{1}, c_map{1}};
        
        % Clean, thinner lines for PC
        state_styles = {'-', '--', '-', '--'}; 
        state_widths = [2, 2, 2, 2]; 
        
        % ---> MIRRORED Layout Column Indexing <---
        if col_reg == 1
            % BG: PC on far left (Col 1), Duration in middle-left (Col 2)
            ax_pca_col = 1;
            ax_dur_col = 2;
        else
            % CB: Duration in middle-right (Col 3), PC on far right (Col 4)
            ax_dur_col = 3;
            ax_pca_col = 4;
        end
        
        % =================================================================
        % PC OVER TIME PLOT
        % =================================================================
        subplot(3, 4, (r-1)*4 + ax_pca_col); hold on;
        for st = 1:4
            mask = state_masks{st};
            if any(mask)
                % Select PC1 or PC2
                if pc_to_plot == 1
                    m_pc = mean(pc1_map(:, mask), 2, 'omitnan');
                else
                    m_pc = mean(pc2_map(:, mask), 2, 'omitnan');
                end
                
                % Extract the specific time window
                c_p = reshape(m_pc(interst_win), 1, []);
                t_p = reshape(t_reach(interst_win), 1, []);
                
                plot(t_p, c_p, 'Color', state_colors{st}, 'LineStyle', state_styles{st}, ...
                    'LineWidth', state_widths(st), 'DisplayName', states{st});
            end
        end
        
        xline(0, '--', 'Color', [0.8 0.8 0.8], 'LineWidth', 1.5, 'HandleVisibility', 'off');
        xlabel('Time (s)'); 
        
        % Keep row condition labels (Warm/Cool/Cold) on the far left ONLY
        if col_reg == 1
            ylabel(sprintf('%s\nPC%d (%.1f%%)', upper(t_name), pc_to_plot, explained(pc_to_plot)), 'FontWeight', 'bold');
        else
            ylabel(sprintf('PC%d (%.1f%%)', pc_to_plot, explained(pc_to_plot)));
        end
        
        if r == 1, title(sprintf('%s: PC%d Over Time', target_region, pc_to_plot)); end
        
        set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); xlim([start_time, stop_time]);
        legend('Location', 'best', 'Box', 'off', 'FontSize', 8);

        % =================================================================
        % DURATION BOXPLOT
        % =================================================================
        subplot(3, 4, (r-1)*4 + ax_dur_col); hold on;
        bp_data_dur = nan(height(T_filt), 4); % Safe preallocation
        
        for st = 1:4
            mask = state_masks{st};
            if any(mask)
                % Extract Durations
                y_data = T_filt.dur_reaches(mask);
                y_data = y_data(~isnan(y_data));
                
                if ~isempty(y_data)
                    bp_data_dur(1:length(y_data), st) = y_data(:);
                    
                    % Add Scatter Overlay
                    x_jittered = st + (rand(1, length(y_data)) - 0.5) * 0.3;
                    scatter(x_jittered, y_data, 30, state_colors{st}, 'filled', ...
                        'MarkerEdgeColor', 'w', 'LineWidth', 0.5, 'HandleVisibility', 'off');
                end
            end
        end
        
        % Clean simple labels 
        x_labels = {'Early', 'Late', 'Early', 'Late'};
        boxplot(bp_data_dur, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
                'Widths', 0.5, 'Labels', x_labels);
                
        set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
        
        ylabel('Duration (sec)');
        if r == 1, title(sprintf('%s: Reach Duration', target_region)); end
        
        set(gca, 'TickDir', 'out', 'LineWidth', 1.5, 'box', 'off'); 
        ylim([0.03, 0.3]); % Match your standard duration limit range
        
    end
end

% --- Global Title & Save ---
custom_title = sprintf('Adaptation Panel (First & Last %d Reaches) | mouse: %s | %s', n_reach_adapt, mouse_name, sess_str);
sgtitle({custom_title, ''}, 'FontSize', 12, 'Interpreter', 'none');

% Name the file dynamically based on which PC was plotted
saveas(gcf, fullfile(mouse_out_folder, sprintf('adaptation_panel_mirrored_PC%d_%s', pc_to_plot, tmp_cat)), 'png');


%%
disp('end, go save a gif')
close all

