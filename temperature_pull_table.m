%% Pool pull and reach rates
clear; close all; clc
% SOLVE: LABELS WHEN THEWRE IS MORW THAN 1 BG OR CB BLOCKS

%% Load data

person = 'teresa';
%person = 'simon';
if strcmp(person,'teresa')
    raw_folder = 'G:\Shared drives\PatonLab\Learning Lab Team Folder Dropbox\Data\TeremonGo';
elseif strcmp(person,'simon')
    raw_folder = 'D:\Learning Lab Dropbox\Learning Lab Team Folder\Patlab protocols\data\TD\behavior_data\raw_data';
end
temp_dir = 'temperatureData';
setup = 'headfixed_dynamicTarget';

group = '20260404_WatchesGroup';
animals = {...
    'Casio',...
    'AudemarsPiguet',...
    'Hublot',...
    'FredericConstant',...
    'PatekPhillipe',...
    'Tissot'};
% group = '20260201_CheeseGroup';
% animals = {...
%     'Feta',...
%     'Brie',...
%     'Manchego',...
%     'Gruyere',...
%     'Flamengo'};

 n_mice = length(animals); 
     
% SESSION
sess_type = 'TM';
n_sess = 10;
% Save output
var_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\var_files',group);
var_folder_save = fullfile(raw_folder,"analysed_data/","var_files/",group,'group');
if ~exist(var_folder_save,"dir"), mkdir(var_folder_save); end
out_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files',group,'group');

% var_folder = fullfile(raw_folder,"analysed_data/","var_files/",group);
% var_folder_save = fullfile(raw_folder,"analysed_data/","var_files/",group,'group');
% if ~exist(var_folder_save,"dir"), mkdir(var_folder_save); end
% out_folder =  fullfile(raw_folder,"analysed_data/","out_files/",group,'group');
% if ~exist(out_folder,"dir"), mkdir(out_folder); end



%% Create Master Tables for Pull and Reach Rates
max_time = 15; 
max_time_reach = 5; 
time_axis = [];
time_axis_reach = [];

% Initialize TWO separate tables
master_pulls = table();
master_reaches = table();
cond_names_str = ["Base", "Warm", "Cool", "Cold"];

for m = 1:n_mice
    mouse_str = sprintf('%i_%s', m, animals{m});
    for s = 1:n_sess
        session_str = sprintf('%s%i',sess_type, s);
        this_path = fullfile(var_folder, mouse_str, session_str);
        file_path = fullfile(this_path, 'log_behavior.mat');
        
        if exist(file_path, "file")
            load(file_path);
            
            % Reconstruct time axes once
            if isempty(time_axis) && exist('pull_rates_every', 'var')
                time_axis = linspace(0, max_time, size(pull_rates_every, 1));
            end
            if isempty(time_axis_reach) && exist('reach_rates', 'var')
                time_axis_reach = linspace(0, max_time_reach, size(reach_rates, 1));
            end
            
            regions = {'BG', 'CB'};
            for r = 1:2
                reg = regions{r};
                if strcmp(reg, 'BG'), idx_list = {BG_base, BG_warm, BG_cool, BG_cold};
                else, idx_list = {CB_base, CB_warm, CB_cool, CB_cold}; end
                
                for i = 1:4
                    % =====================================================
                    % 1. BUILD PULL TABLE
                    % =====================================================
                    if isfield(idx_list{i}, 'first_pull_idx') && exist('pull_rates_every', 'var')
                        pull_trial_idx = idx_list{i}.first_pull_idx;
                        n_pulls = length(pull_trial_idx);
                        
                        if n_pulls > 0
                            T_p = table();
                            T_p.mouse   = repmat(m, n_pulls, 1);
                            T_p.session = repmat(s, n_pulls, 1);
                            T_p.region  = repmat(string(reg), n_pulls, 1);
                            T_p.temp    = repmat(cond_names_str(i), n_pulls, 1);
                            
                            T_p.pull_every = pull_rates_every(:, 1:n_pulls)';
                            T_p.pull_first = pull_rates_first(:, 1:n_pulls)';
                            T_p.is_pull_trial = pull_trial_idx(:);
                            
                            master_pulls = [master_pulls; T_p];
                        end
                    end
                    
                    % =====================================================
                    % 2. BUILD REACH TABLE
                    % =====================================================
                    if isfield(idx_list{i}, 'trial_reach_idx') && exist('reach_rates', 'var')
                        reach_trial_idx = idx_list{i}.trial_reach_idx;
                        n_reaches = length(reach_trial_idx);
                        
                        if n_reaches > 0
                            T_r = table();
                            T_r.mouse   = repmat(m, n_reaches, 1);
                            T_r.session = repmat(s, n_reaches, 1);
                            T_r.region  = repmat(string(reg), n_reaches, 1);
                            T_r.temp    = repmat(cond_names_str(i), n_reaches, 1);
                            
                            T_r.reach_rate = reach_rates(:, 1:n_reaches)';
                            T_r.is_reach_trial = reach_trial_idx(:);
                            
                            master_reaches = [master_reaches; T_r];
                        end
                    end
                end
            end
        end
    end
end


%% Filter Tables
close all

mouse_id = 6; 
sesses = 1:10;

s_name_short = 'S';


if length(mouse_id)==1
mouse_name = animals{mouse_id};
else
    mouse_name = 'group';
end

% Filter Pulls
idx_keep_pulls = ismember(master_pulls.mouse, mouse_id) & ismember(master_pulls.session, sesses);
T_filt = master_pulls(idx_keep_pulls, :); % Keep T_filt for the pull plots

% Filter Reaches
idx_keep_reaches = ismember(master_reaches.mouse, mouse_id) & ismember(master_reaches.session, sesses);
T_filt_reaches = master_reaches(idx_keep_reaches, :); % Use this for reach plots



% 2. Format the Sessions for the Title
if length(sesses) == 1
    sess_str = sprintf('session %d', sesses);
    sess_str_s = sprintf('%s%d',s_name_short, sesses);

elseif isequal(diff(sesses), ones(1, length(sesses)-1)) % If they are consecutive (e.g., 1:4)
    sess_str = sprintf('sessions %d-%d', min(sesses), max(sesses));
    sess_str_s = sprintf('%s%d-%d',s_name_short, min(sesses), max(sesses));
else % If they are jumping around (e.g., [1, 3, 5])
    sess_str = sprintf('sessions %s', strjoin(string(sesses), ','));
    sess_str_s = sprintf('%s%d-_-%d',s_name_short, min(sesses), max(sesses));

end

% Create folder
mouse_out_folder = fullfile(out_folder,'pulls',mouse_name,sess_str_s);
if ~exist(mouse_out_folder,"dir"), mkdir(mouse_out_folder); end


%%
% =========================================================================
% --- SETUP COLORS & NAMES ---
% =========================================================================
base_bg_clr = [0, 0, 0];       
base_cb_clr = [0.4, 0.4, 0.4]; 
warm_clr = [139,0,0]./256;
cool_clr = [0,139,139]./256;
cold_clr = [0,255,255]./256;
axeOpt = {'linewidth',1.5,'box','off','GridAlpha',0.05,'ticklength',[1,1]*.01,'fontsize',10, 'TickDir','out'};

cond_names = {'Base', 'Warm', 'Cool', 'Cold'};
bg_colors = {base_bg_clr, warm_clr, cool_clr, cold_clr};
cb_colors = {base_cb_clr, warm_clr, cool_clr, cold_clr};



%% Figure: Pull Rates w/ Stats
figure('Position', [100, 100, 1059, 700], 'Color', 'w'); 
rate_types = {'pull_every', 'pull_first'};
titles_pull = {'Every Pull', 'First Pull Only'};

for col = 1:2 % Every vs First
    for row = 1:2 % BG vs CB
        subplot(2, 2, (row-1)*2 + col); hold on;
        this_reg = reshape(["BG", "CB"], [], 1);
        reg = this_reg(row);
        clr_set = {bg_colors, cb_colors}; % Choose based on row
        
        % Get Base peaks for stats
        base_rows = T_filt.region == reg & T_filt.temp == "Base" & T_filt.is_pull_trial == 1;
        [~, p_idx] = max(T_filt.(rate_types{col})(base_rows, :), [], 2);
        base_peaks = time_axis(p_idx);
        
        stats_text = {};
        for i = 1:4
            % Extract rows for this specific condition
            row_idx = T_filt.region == reg & T_filt.temp == cond_names_str(i) & T_filt.is_pull_trial == 1;
            
            if any(row_idx)
                data_mat = T_filt.(rate_types{col})(row_idx, :);
                curve = mean(data_mat, 1, 'omitnan');
                plot(time_axis, curve, 'Color', clr_set{row}{i}, 'LineWidth', 2, 'DisplayName', cond_names_str(i));
                
                % Peak Stats
                [max_val, max_idx] = max(curve);
                if i > 1 && ~isempty(base_peaks)
                    [~, p_idx_cond] = max(data_mat, [], 2);
                    p_val = ranksum(base_peaks, time_axis(p_idx_cond));
                    if p_val < 0.05
                        text(time_axis(max_idx), max_val*1.05, '*', 'FontSize', 20, 'HorizontalAlignment', 'center');
                    end
                    stats_text{end+1} = sprintf('%s%s: p=%.3f', (p_val<0.05)*'*', cond_names_str(i), p_val);
                end
            end
        end
        title(sprintf('%s: %s', reg, titles_pull{col}));
        if ~isempty(stats_text), text(0.98, 0.95, stats_text, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 8); end
        set(gca, axeOpt{:}); xlim([0, time_axis(end)]);
        if row == 2 && col == 2, lgd = legend('Location', 'southeast', 'Box', 'off'); lgd.Position(2) = lgd.Position(2) + 0.08; end
    end
end


custom_title = sprintf('Pull rates | mouse: %s | %s | %s', mouse_name, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf,fullfile(mouse_out_folder,'pull_rates.png'),'png');

%% Figure: Reach Rates w/ Stats
figure('Position', [100, 100, 1000, 400], 'Color', 'w'); % Made shorter for a 1x2 layout

for r = 1:2 % BG vs CB
    subplot(1, 2, r); hold on;
    this_reg = ["BG", "CB"];
    reg = this_reg(r);
    clr_set = {bg_colors, cb_colors}; % Choose based on region
    
    % Get Base peaks for stats (USING T_filt_reaches)
    base_rows = T_filt_reaches.region == reg & T_filt_reaches.temp == "Base" & T_filt_reaches.is_reach_trial == 1;
    [~, p_idx] = max(T_filt_reaches.reach_rate(base_rows, :), [], 2);
    base_peaks = time_axis_reach(p_idx);
    
    stats_text = {};
    for i = 1:4
        % Extract rows for this specific condition
        row_idx = T_filt_reaches.region == reg & T_filt_reaches.temp == cond_names_str(i) & T_filt_reaches.is_reach_trial == 1;
        
        if any(row_idx)
            % Extract data (USING T_filt_reaches.reach_rate)
            data_mat = T_filt_reaches.reach_rate(row_idx, :);
            curve = mean(data_mat, 1, 'omitnan');
            plot(time_axis_reach, curve, 'Color', clr_set{r}{i}, 'LineWidth', 2, 'DisplayName', cond_names_str(i));
            
            % Peak Stats
            [max_val, max_idx] = max(curve);
            if i > 1 && ~isempty(base_peaks)
                [~, p_idx_cond] = max(data_mat, [], 2);
                p_val = ranksum(base_peaks, time_axis_reach(p_idx_cond));
                if p_val < 0.05
                    text(time_axis_reach(max_idx), max_val*1.05, '*', 'FontSize', 20, 'HorizontalAlignment', 'center');
                end
                stats_text{end+1} = sprintf('%s%s: p=%.3f', (p_val<0.05)*'*', cond_names_str(i), p_val);
            end
        end
    end
    
    title(sprintf('%s: Reach Rate', reg));
    xlabel('Time from Init (s)');
    if r == 1, ylabel('Rate (Hz)'); end
    
    % Print stats text in the top right
    if ~isempty(stats_text)
        text(0.98, 0.95, stats_text, 'Units', 'normalized', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', 8); 
    end
    
    % Apply aesthetics
    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
    xlim([0, time_axis_reach(end)]);
    
    % Legend on the second subplot
    if r == 2
        lgd = legend('Location', 'southeast', 'Box', 'off'); 
    end
end

% Title and Save
custom_title = sprintf('Reach rates | mouse: %s | %s', mouse_name, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf, fullfile(mouse_out_folder, 'reach_rates.png'), 'png');


%% Figure: Session-by-Session Evolution with Y-Offset (Classic Syntax)
this_mouse_name = animals{mouse_id(1)}; 
figure('Position', [100, 100, 900, 800], 'Color', 'w');

% Define vertical spacing between sessions
y_offset_step = 0.5; % Hz units; adjust based on your rate magnitudes
cond_str = ["Base", "Warm", "Cool", "Cold"];
regions = ["BG", "CB"];
rate_to_plot = 'pull_first'; 

for r = 1:2
    subplot(1, 2, r); hold on;
    this_reg = regions(r);
    
    % Pick color set using standard if-else for compatibility
    if r == 1
        this_clrs = bg_colors;
    else
        this_clrs = cb_colors;
    end
    
    % Get unique sessions available for this filtered mouse
    available_sess = unique(T_filt.session);
    
    for s_idx = 1:length(available_sess)
        s_val = available_sess(s_idx);
        
        % Calculate current y-offset for this session
        current_offset = (s_idx - 1) * y_offset_step;
        
        % Draw a light baseline for each session
        line([0, time_axis(end)], [current_offset, current_offset], ...
            'Color', [0.8 0.8 0.8], 'LineWidth', 0.5, 'HandleVisibility', 'off');
        
        for i = 1:4
            % Filter table for: this region, this session, this condition
            idx = T_filt.region == this_reg & ...
                  T_filt.session == s_val & ...
                  T_filt.temp == cond_str(i) & ...
                  T_filt.is_pull_trial == 1;
            
            if any(idx)
                % Calculate session mean from the table
                % T_filt.(rate_to_plot) returns the matrix, (idx, :) selects the trials
                data_subset = T_filt.(rate_to_plot)(idx, :);
                curve = mean(data_subset, 1, 'omitnan');
                
                % Plot with vertical offset
                plot(time_axis, curve + current_offset, ...
                    'Color', this_clrs{i}, 'LineWidth', 1.8, 'DisplayName', char(cond_str(i)));
            end
        end
        
        % Label the session on the left side of the axis
        text(-time_axis(end)*0.02, current_offset + (y_offset_step*0.1), ...
            sprintf('S%d', s_val), 'FontWeight', 'bold', 'HorizontalAlignment', 'right', 'FontSize', 9);
    end
    
    title(sprintf('%s: Session Evolution (%s)', char(this_reg), strrep(rate_to_plot,'_',' ')));
    xlabel('Time (s)');
    if r == 1, ylabel('Rate (Hz) + Session Offset'); end
    xlim([0, time_axis(end)]);
    
    % Apply axis options if they exist
    if exist('axeOpt', 'var')
        set(gca, axeOpt{:});
    else
        set(gca, 'TickDir', 'out', 'Box', 'off');
    end
    set(gca, 'YTick', []); % Hide the global Y-axis ticks as they don't apply to the offsets
end

% Add legend to the second plot
%legend('Location', 'northeast', 'Box', 'off');
% Title and Save
custom_title = sprintf('Pulls evolution | mouse: %s | %s', mouse_name, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf, fullfile(mouse_out_folder, 'pulls_evolution_bySess.png'), 'png');


%% Figure: Stacked Sessions (Warm -> Base -> Cool -> Cold)
this_mouse_name = animals{mouse_id(1)}; 
figure('Position', [2100, 50, 1000, 950], 'Color', 'w');

% --- PARAMETERS ---
y_offset_intra = 0.14;     
gap_between_groups = 0.2;  
% REORDERED: Warm first, then Base, Cool, Cold
cond_str = ["Warm", "Base", "Cool", "Cold"]; 
regions = ["BG", "CB"];
rate_to_plot = 'pull_first'; 

for r = 1:2
    subplot(1, 2, r); hold on;
    this_reg = regions(r);
    if r == 1, this_clrs = bg_colors; else, this_clrs = cb_colors; end
    
    available_sess = unique(T_filt.session);
    n_sess_total = length(available_sess);
    current_y_base = 0; 
    
    for i = 1:4 
        this_cond = cond_str(i);
        % Map the current condition name back to your original color indices
        % (Assuming bg_colors order was [Base, Warm, Cool, Cold])
        if this_cond == "Base", c_idx = 1;
        elseif this_cond == "Warm", c_idx = 2;
        elseif this_cond == "Cool", c_idx = 3;
        else, c_idx = 4; end
        
        found_data_in_group = false;
        
        for s_idx = 1:n_sess_total
            s_val = available_sess(s_idx);
            
            idx = T_filt.region == this_reg & ...
                  T_filt.session == s_val & ...
                  T_filt.temp == this_cond & ...                  
                  T_filt.is_pull_trial == 1;
            
            if any(idx)
                found_data_in_group = true;
                
                % 1. Calculate Mean Curve
                data_subset = T_filt.(rate_to_plot)(idx, :);
                curve = mean(data_subset, 1, 'omitnan');
                
                % 2. INVERTED TRANSPARENCY: Earlier (lower s_idx) = More solid
                % Earlier sessions get higher alpha, later sessions get lower alpha
                if n_sess_total > 1
                    alpha_val = 1.0 - (0.7 * (s_idx-1)/(n_sess_total-1));
                else
                    alpha_val = 1.0;
                end
                
                % 3. Plot Curve
                p = plot(time_axis, curve + current_y_base, ...
                    'Color', this_clrs{c_idx}, 'LineWidth', 1.5);
                p.Color(4) = alpha_val; 
                
                % 4. Dashed Median Bar (Matching inverted transparency)
                [max_val, max_idx] = max(curve);
                peak_time = time_axis(max_idx);
                
                m_bar = line([peak_time, peak_time], [current_y_base, current_y_base + max_val], ...
                    'Color', this_clrs{c_idx}, 'LineStyle', '-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
                m_bar.Color(4) = alpha_val; 
                
                % Label session
                text(-time_axis(end)*0.02, current_y_base, sprintf('S%d', s_val), ...
                    'FontSize', 7, 'HorizontalAlignment', 'right', 'Color', [0.5 0.5 0.5]);
                
                current_y_base = current_y_base + y_offset_intra;
            end
        end
        
        if found_data_in_group
            text(time_axis(end)*1.02, current_y_base - (y_offset_intra/2), char(this_cond), ...
                'FontSize', 9, 'Color', this_clrs{c_idx}, 'FontWeight', 'bold');
            current_y_base = current_y_base + gap_between_groups;
        end
    end
    
    title(sprintf('%s: Session Evolution', char(this_reg)));
    xlabel('Time (s)');
    xlim([0, time_axis(end) * 1.15]);
    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
    set(gca, 'YTick', []); 
end

% Title and Save
custom_title = sprintf('Pulls evolution (First pull) | mouse: %s | %s', mouse_name, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf, fullfile(mouse_out_folder, 'pulls_evolution.png'), 'png');


%% Figure: Stacked Sessions for Reach Rates (Warm -> Base -> Cool -> Cold)
this_mouse_name = animals{mouse_id(1)}; 
figure('Position', [2100, 50, 1000, 950], 'Color', 'w');
% --- PARAMETERS ---
%y_offset_intra = 0.15;     
y_offset_intra = 0.4;     
gap_between_groups = 0.3;  
% REORDERED: Warm first, then Base, Cool, Cold
cond_str = ["Warm", "Base", "Cool", "Cold"]; 
regions = ["BG", "CB"];
rate_to_plot = 'reach_rate'; % Updated to reach rates

for r = 1:2
    subplot(1, 2, r); hold on;
    this_reg = regions(r);
    if r == 1, this_clrs = bg_colors; else, this_clrs = cb_colors; end
    
    % USE T_filt_reaches HERE
    available_sess = unique(T_filt_reaches.session);
    n_sess_total = length(available_sess);
    current_y_base = 0; 
    
    for i = 1:4 
        this_cond = cond_str(i);
        % Map the current condition name back to your original color indices
        if this_cond == "Base", c_idx = 1;
        elseif this_cond == "Warm", c_idx = 2;
        elseif this_cond == "Cool", c_idx = 3;
        else, c_idx = 4; end
        
        found_data_in_group = false;
        
        for s_idx = 1:n_sess_total
            s_val = available_sess(s_idx);
            
            % USE T_filt_reaches HERE
            idx = T_filt_reaches.region == this_reg & ...
                  T_filt_reaches.session == s_val & ...
                  T_filt_reaches.temp == this_cond & ...                  
                  T_filt_reaches.is_reach_trial == 1; 
            
            if any(idx)
                found_data_in_group = true;
                
                % 1. Calculate Mean Curve (USE T_filt_reaches HERE)
                data_subset = T_filt_reaches.(rate_to_plot)(idx, :);
                curve = mean(data_subset, 1, 'omitnan');
                
                % 2. INVERTED TRANSPARENCY: Earlier (lower s_idx) = More solid
                if n_sess_total > 1
                    alpha_val = 1.0 - (0.7 * (s_idx-1)/(n_sess_total-1));
                else
                    alpha_val = 1.0;
                end
                
                % 3. Plot Curve (using time_axis_reach)
                p = plot(time_axis_reach, curve + current_y_base, ...
                    'Color', this_clrs{c_idx}, 'LineWidth', 1.5);
                p.Color(4) = alpha_val; 
                
                % 4. Dashed Median Bar (Matching inverted transparency)
                [max_val, max_idx] = max(curve);
                peak_time = time_axis_reach(max_idx);
                
                m_bar = line([peak_time, peak_time], [current_y_base, current_y_base + max_val], ...
                    'Color', this_clrs{c_idx}, 'LineStyle', '-', 'LineWidth', 1.5, 'HandleVisibility', 'off');
                m_bar.Color(4) = alpha_val; 
                
                % Label session
                text(-time_axis_reach(end)*0.02, current_y_base, sprintf('S%d', s_val), ...
                    'FontSize', 7, 'HorizontalAlignment', 'right', 'Color', [0.5 0.5 0.5]);
                
                current_y_base = current_y_base + y_offset_intra;
            end
        end
        
        if found_data_in_group
            text(time_axis_reach(end)*1.02, current_y_base - (y_offset_intra/2), char(this_cond), ...
                'FontSize', 9, 'Color', this_clrs{c_idx}, 'FontWeight', 'bold');
            current_y_base = current_y_base + gap_between_groups;
        end
    end
    
    title(sprintf('%s: Session Evolution', char(this_reg)));
    xlabel('Time from Init (s)'); 
    xlim([0, time_axis_reach(end) * 1.15]); 
    if exist('axeOpt', 'var'), set(gca, axeOpt{:}); end
    set(gca, 'YTick', []); 
end

% Title and Save
custom_title = sprintf('Evolution: reach rate | mouse: %s | %s', mouse_name, sess_str);
sgtitle(custom_title, 'FontSize', 12);
saveas(gcf, fullfile(mouse_out_folder, 'reachRate_evolution.png'), 'png');

%% 
disp('done')


