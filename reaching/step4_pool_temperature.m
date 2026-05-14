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
out_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files',group,'group');
mat_save = fullfile(mat_folder,'group');
if ~exist(out_folder, "dir"), mkdir(out_folder); end
if ~exist(mat_save, "dir"), mkdir(mat_save); end

n_mice = length(animals);
n_sess = 5;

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

% 2. Load Data and Build Table
for m = 1:n_mice
    mouse_this = sprintf('%i_%s', m, animals{m});

    for s = 1:n_sess
        session_this = sprintf('TM%i', s);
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
            tortuos = tortuosity(:);
            cat_reaches   = cat_reach(:);
            suc_reaches   = suc_reach(:);
            hit_reaches   = hit_reach(:);
            mouse      = repmat(m, num_reaches, 1);
            session    = repmat(s, num_reaches, 1);

            % 2D Matrices [Time x Reaches] -> [Reaches x Time]
            eucDist  = distance_mm';
            velocityDist = velocity_mm_pad';
            distTrav = dist_travelled';
            totalSpd = total_spd';

            % 3D Matrices [Time x 3 x Reaches] -> [Reaches x Time]
            % (permute prevents dimension bugs if there is only 1 reach!)
            posX = squeeze(pos_xyz(:, :, 1))';
            posY = squeeze(pos_xyz(:, :, 2))';
            posZ = squeeze(pos_xyz(:, :, 3))';

            spdX = squeeze(spd_xyz(:, :, 1))';
            spdY = squeeze(spd_xyz(:, :, 2))';
            spdZ = squeeze(spd_xyz(:, :, 3))';

            % --- 3. Construct Session Table and Append ---
            T_sess = table(mouse, session, region, temp, ...
                tortuos, cat_reaches, suc_reaches, hit_reaches, ...
                eucDist, velocityDist, distTrav, totalSpd, ...
                posX, posY, posZ, spdX, spdY, spdZ);

            master_table = [master_table; T_sess];
        end
    end
end

%% Save
save(fullfile(mat_save,['polled_reaching_temp_',norm_name,'.mat']),'master_table')

%% ========================================================================
% --- 3. USER SELECTION: FILTER THE TABLE ---
% =========================================================================
close all

mouse_id = 1;
if length(mouse_id)==1
mouse_name = animals{mouse_id};
else
    mouse_name = 'all_pooled';
end
sesses = 1:5;
cats = 1;
%cats = [1,2];
porposeful_cond = ~isnan(hit_reaches);

% Define your rules simply:
idx_keep = ismember(master_table.mouse, mouse_id) & ... % Which mice?
    ismember(master_table.session, sesses) & ... % Which sessions?
    ismember(master_table.hit_reaches, porposeful_cond) & ... % porpuseful?
    ismember(master_table.cat_reaches, cats);               % Which categories? (e.g. 1, or [1,2])

% Create your filtered working table
T_filt = master_table(idx_keep, :);

tmp_m = strcat('_',mouse_name);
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
else % If they are jumping around (e.g., [1, 3, 5])
    sess_str = sprintf('sessions %s', strjoin(string(sesses), ','));
end

%% ========================================================================
% --- PLOT 1: DISTANCE & VELOCITY (TABLE VERSION) ---
% =========================================================================
figure('Position', [2234 175 1362 700], 'Color', 'w');
axeOpt = fig.axeOpt;
% Map the table columns we want to plot
plot_vars = {'eucDist', 'velocityDist'};
y_labels  = {'Euclidean Dist (mm)', 'Velocity (mm/bin)'};
regions   = ["BG", "CB"];
start_time = -.35;
stop_time = 0.1;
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
        if ~isempty(n_text)
            text(0.02, 0.05, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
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

        % ---> LEGEND ON BOTTOM RIGHT (southeast) <---
        if row == 1, legend('Location', 'northeast', 'Box', 'off'); end
        if row == 2, legend('Location', 'southeast', 'Box', 'off'); end
    end
end
custom_title = sprintf('Distance to water & velocity | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(out_folder,strcat('EucDistVel',tmp_m,tmp_cat)),'png');


%%
%% ========================================================================
% --- PLOT: DISTANCE TRAVELLED & TOTAL SPEED (TABLE VERSION) ---
% =========================================================================
figure('Position', [2234 175 1362 700], 'Color', 'w');

% Map the new table columns we want to plot!
plot_vars = {'distTrav', 'totalSpd'};
y_labels  = {'Distance Travelled (mm)', 'Total 3D Speed (mm/s)'};
regions   = ["BG", "CB"];

start_time = -.4;
stop_time = 0.15;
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
        if ~isempty(n_text)
            text(0.02, 0.05, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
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

        % ---> LEGEND ON BOTTOM RIGHT (southeast) <---
        if row == 1, legend('Location', 'southeast', 'Box', 'off'); end
    end
end
custom_title = sprintf('Distance travelled & total speed | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(out_folder,strcat('EucDistVel_',tmp_m,'_',tmp_cat)),'png');


%%
%% ========================================================================
% --- PLOT: VELOCITY DISTANCE (TOP) & TOTAL SPEED (BOTTOM) ---
% =========================================================================
figure('Position', [2234 175 1362 700], 'Color', 'w'); 
% Map the table columns for the Top (row 1) and Bottom (row 2)
plot_vars  = {'velocityDist', 'totalSpd'};
y_labels   = {'Velocity (mm/bin)', 'Total 3D Speed (mm/s)'};
row_titles = {'Velocity towards water', 'Total speed'}; % <--- NEW: Custom titles per row
regions    = ["BG", "CB"];
start_time = -.3;
stop_time = 0.1;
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
            legend('Location', 'southeast', 'Box', 'off'); 
        end
    end
end
custom_title = sprintf('velocity toward water & total speed | mouse: %s | %s | %s', mouse_name, reach_str, sess_str);
sgtitle(custom_title, 'FontSize', 12);

saveas(gcf,fullfile(out_folder,strcat('velocity_and_speed',tmp_m,'_',tmp_cat)),'png');
print(gcf, fullfile(out_folder, ['velocity_and_speed',tmp_m,'_',tmp_cat,'.pdf']), '-dpdf', '-painters');


%%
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
saveas(gcf,fullfile(out_folder,strcat('3d_trajectories',tmp_m,'_',tmp_cat)),'png');


%%
% =========================================================================
% --- PRE-CALCULATE SHARED LIMITS FOR BOTH REGIONS ---
% =========================================================================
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
        
    save_path = fullfile(out_folder, clean_filename);
    
    % Call your custom rotation script
    rotate_and_save_3Dplot(fps, save_path);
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
saveas(gcf, fullfile(out_folder, strcat('2d_trajectories_sem_', tmp_m, '_', tmp_cat)), 'png');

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
saveas(gcf,fullfile(out_folder,strcat('pca_pooled_pc1_pc2',tmp_m,'_',tmp_cat)),'png');

% saveas(gcf, fullfile(out_folder, strcat('')), 'png');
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
saveas(gcf,fullfile(out_folder,strcat('tortuosity',tmp_m,'_',tmp_cat)),'png');

%% ========================================================================
% --- PLOT: HIT RATE & SUCCESS RATE (2x2 GRID) ---
% =========================================================================
figure('Position', [2500, 100, 900, 700], 'Color', 'w');

regions    = ["BG", "CB"];
row_labels = {'Hit Rate', 'Success Rate'};

% Find all unique Mouse + Session combinations
unique_sess = unique(T_filt(:, {'mouse', 'session'}));
n_total_sessions = height(unique_sess);

for row = 1:2
    for col = 1:2
        subplot(2, 2, (row-1)*2 + col); hold on;
        
        target_region = regions(col);
        n_text = {}; 
        
        % Preallocate array for the boxplot: [Sessions x 4 Temperatures]
        bp_data = nan(n_total_sessions, 4);
        
        for i = 1:4
            target_temp = cond_names_str(i);
            
            % --- 1. Get TOTAL Hits/Successes for the Annotation ---
            % Create a condition-wide filter first (with shared baseline fix)
            if target_temp == "Base"
                cond_idx = (T_filt.temp == target_temp);
            else
                cond_idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
            end
            
            % Sum all the 1s for the entire condition
            if row == 1
                total_count = sum(T_filt.hit_reaches(cond_idx) == 1);
                annot_label = 'hits';
            else
                total_count = sum(T_filt.suc_reaches(cond_idx) == 1);
                annot_label = 'succ';
            end
            
            % --- 2. Calculate Rates per Session ---
            for s_idx = 1:n_total_sessions
                curr_m = unique_sess.mouse(s_idx);
                curr_s = unique_sess.session(s_idx);
                
                % Filter down to just THIS session
                sess_idx = cond_idx & (T_filt.mouse == curr_m) & (T_filt.session == curr_s);
                
                if row == 1
                    raw_data = T_filt.hit_reaches(sess_idx);
                else
                    raw_data = T_filt.suc_reaches(sess_idx);
                end
                
                clean_data = raw_data(~isnan(raw_data)); 
                
                if ~isempty(clean_data)
                    % Rate = Mean of 1s and 0s
                    bp_data(s_idx, i) = mean(clean_data); 
                end
            end
            
            % --- 3. Plot Valid Sessions (Scatter) ---
            y_data = bp_data(:, i);
            y_data = y_data(~isnan(y_data)); 
            
            if ~isempty(y_data)
                if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
                
                x_jittered = i + (rand(1, length(y_data)) - 0.5) * 0.3;
                
                scatter(x_jittered, y_data, 50, c_rgb, 'filled', ...
                    'MarkerEdgeColor', 'w', 'LineWidth', 1, 'HandleVisibility', 'off');
                    
                % Add the TOTAL hits/success count to the text array!
                n_text{end+1} = sprintf('%s: %d %s', target_temp, total_count, annot_label);
            end
        end
        
        % --- 4. Draw the Light Gray Boxplots ---
        boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
                'Widths', 0.5, 'Labels', cellstr(cond_names_str));
                
        set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
        
        % --- 5. Annotations & Formatting ---
        if ~isempty(n_text)
            % ---> MOVED TO BOTTOM RIGHT <---
            text(0.98, 0.05, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
        end
        
        ylabel(row_labels{row}); 
        
        % Add padding string '' to title to prevent overlapping with row above it
        title({'', sprintf('%s: %s', target_region, row_labels{row})}, 'Interpreter', 'none');
        
        % Lock the y-axis to [0, 1] since these are rates
        if row == 1, ylim([.1, 1.05]); 
        elseif row == 2, ylim([.1, 1.05]); 
        end
        
        set(gca, 'TickDir', 'out');
        if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
    end
end

% Custom dynamic title
sgtitle({sprintf('Performance Metrics | %s | %s', mouse_name, sess_str), ''}, ...
    'FontSize', 12, 'Interpreter', 'none');
saveas(gcf,fullfile(out_folder,strcat('performance_',tmp_m,'_',tmp_cat)),'png');
print(gcf, fullfile(out_folder, ['performance_',tmp_m,'_',tmp_cat,'.pdf']), '-dpdf', '-painters');




%% Ratio of lifted to resting 
% Define your rules simply:
idx_keep = ismember(master_table.mouse, mouse_id) & ... % Which mice?
    ismember(master_table.session, sesses) & ... % Which sessions?
    ismember(master_table.hit_reaches, porposeful_cond) & ... % porpuseful?
    ismember(master_table.cat_reaches, [1,2]);               % Which categories? (e.g. 1, or [1,2])

% Create your filtered working table
T_filt = master_table(idx_keep, :);
%%========================================================================
% --- PLOT: RATIO OF LIFTED/RESTING REACHES PER SESSION ---
% =========================================================================
figure('Position', [2500, 100, 900, 500], 'Color', 'w');
regions = ["BG", "CB"];

% Find all the unique Mouse + Session combinations in your filtered data
unique_sess = unique(T_filt(:, {'mouse', 'session'}));
n_total_sessions = height(unique_sess);

for col = 1:2
    subplot(1, 2, col); hold on;
    
    target_region = regions(col);
    n_text = {}; 
    
    % Preallocate array for the boxplot: [Sessions x 4 Temperatures]
    bp_data = nan(n_total_sessions, 4);
    
    % --- 1. Calculate Ratios & Draw Scatter ---
    for i = 1:4
        target_temp = cond_names_str(i);
        
        % ---> NEW: Get condition-wide counts for the annotation <---
        if target_temp == "Base"
            cond_idx = (T_filt.temp == target_temp);
        else
            cond_idx = (T_filt.region == target_region) & (T_filt.temp == target_temp);
        end
        
        % Sum the categories across the entire condition
        total_resting = sum(T_filt.cat_reaches(cond_idx) == 1);
        total_lifted  = sum(T_filt.cat_reaches(cond_idx) == 2);
        
        % Calculate the ratio for EACH session independently
        for s_idx = 1:n_total_sessions
            curr_m = unique_sess.mouse(s_idx);
            curr_s = unique_sess.session(s_idx);
            
            % Filter for this specific session + condition
            sess_idx = cond_idx & (T_filt.mouse == curr_m) & (T_filt.session == curr_s);
            
            % Count the reach types in this session
            num_lifted  = sum(T_filt.cat_reaches(sess_idx) == 2);
            num_resting = sum(T_filt.cat_reaches(sess_idx) == 1);
            
            % Calculate Ratio (Safeguard against division by zero)
            if num_resting > 0
                bp_data(s_idx, i) = num_lifted / (num_resting+num_lifted);
            elseif num_lifted > 0
                bp_data(s_idx, i) = NaN; % If there were only lifted reaches, omit
            end
        end
        
        % Extract valid ratios for plotting scatter
        y_data = bp_data(:, i);
        y_data = y_data(~isnan(y_data)); 
        
        if ~isempty(y_data)
            if col == 1, c_rgb = bg_colors{i}; else, c_rgb = cb_colors{i}; end
            
            % Add random X-jitter around the center 'i'
            x_jittered = i + (rand(1, length(y_data)) - 0.5) * 0.3;
            
            scatter(x_jittered, y_data, 50, c_rgb, 'filled', ...
                'MarkerEdgeColor', 'w', 'LineWidth', 1, 'HandleVisibility', 'off');
                
            % ---> NEW: Append condition totals to annotation <---
            n_text{end+1} = sprintf('%s: %d Rest, %d Lift', target_temp, total_resting, total_lifted);
        end
    end
    
    % --- 2. Draw the Light Gray Boxplots ---
    boxplot(bp_data, 'Colors', [0.6 0.6 0.6], 'Symbol', '', ...
            'Widths', 0.5, 'Labels', cellstr(cond_names_str));
            
    set(findobj(gca, 'Tag', 'Box'), 'LineWidth', 1.5);
    
    % --- 3. Annotations & Formatting ---
    if ~isempty(n_text)
        % ---> SPLIT ANNOTATION POSITIONS FOR BG VS CB <---
        if col == 2 
            % CG: Kept on the Right 
            text(0.98, 0.95, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                 'VerticalAlignment', 'top', 'HorizontalAlignment', 'right');
        else 
            % BB: Moved to the Left
            text(0.02, 0.95, n_text, 'Units', 'normalized', 'FontSize', 10, ...
                 'VerticalAlignment', 'top', 'HorizontalAlignment', 'left');
        end
    end

    ylabel('Ratio (Lifted / Lifted+Resting)');
    title(sprintf('%s', target_region), ...
        'Interpreter', 'none', 'Units', 'normalized', 'Position', [0.5, 0.98, 0]);

    set(gca, 'TickDir', 'out');
    
    % Reference line at Ratio = 1
    yline(1, 'k:', 'LineWidth', 1, 'HandleVisibility', 'off');
    %ylim([0 1.01])
%    ylim([0 .85])
    
    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
end

sgtitle({sprintf('ratio of lifted reaches | %s | %s', mouse_name, sess_str),''}, ...
    'FontSize', 12, 'Interpreter', 'none');
saveas(gcf,fullfile(out_folder,strcat('lifted_ratio',tmp_m,'_',tmp_cat)),'png');
print(gcf, fullfile(out_folder, ['lifted_ratio',tmp_m,'_',tmp_cat,'.pdf']), '-dpdf', '-painters');


