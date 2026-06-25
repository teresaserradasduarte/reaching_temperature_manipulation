%% Daily figure - from log files
clear; close all; clc
% SOLVE: LABELS WHEN THEWRE IS MORW THAN 1 BG OR CB BLOCKS

%% Load data
person = 'teresa';
%person = 'simon';
if strcmp(person,'teresa')
    %raw_folder = 'G:\Shared drives\PatonLab\Learning Lab Team Folder Dropbox\Data\TeremonGo';
    raw_folder = 'Z:\shared-paton\teremon\behavior_data';
elseif strcmp(person,'simon')
    raw_folder = 'D:\Learning Lab Dropbox\Learning Lab Team Folder\Patlab protocols\data\TD\behavior_data\raw_data';
end
group = '20260404_WatchesGroup';
temp_dir = 'temperatureData';
%setup = 'headfixed_dynamicTarget';
animals = {...
    'Casio',...
    'AudemarsPiguet',...
    'Hublot',...
    'FredericConstant',...
    'PatekPhillipe',...
    'Tissot'};
animal_idx = 1;
mouse = sprintf('%i_%s',animal_idx,animals{animal_idx});

% SESSION
%sess_idx = 10;
for sess_idx=1:10
    session = sprintf('%s%i','TM',sess_idx);

    % Save output
    var_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\var_files',group,mouse,session);
    if ~exist(var_folder,"dir"), mkdir(var_folder); end
    out_folder = fullfile('Z:\shared-paton\teremon\TeremonGo\analysed_data\out_files',group,mouse,session,'with_Th');
    if ~exist(out_folder,"dir"), mkdir(out_folder); end

    %% Clean too early pulls
    threshold_ITI = 3;

    % Figure properties
    axeOpt = {'linewidth',1.5,'box','off','GridAlpha',0.05,'ticklength',[1,1]*.01,'fontsize',10, 'TickDir','out'};
    warm_clr = [139,0,0]./256;
    cool_clr = [0,139,139]./256;
    cold_clr = [0,255,255]./256;

    %% Path
    rootdir = strcat(raw_folder,filesep,group,filesep,filesep,mouse,filesep,session);
    tempdir = strcat(raw_folder,filesep,temp_dir,filesep,group,filesep,mouse,filesep,session);
    %rootdir = pwd;

    % Search string
    searchstr_log = '*GlobalLogInt';
    %searchstr_load_cells = '*paws_loadCells';
    searchstr_cam = '*cam_metadata';
    %searchstr_water_pos = '*WaterPosition_steps';
    searchstr_temperature_log = '*TempLogInt';
    searchstr_actual_tempBG = '*ActualTempTec2';
    searchstr_actual_tempCB = '*ActualTempTec1';
    searchstr_tempBlocks = '*temperature_blocks';

    % Files
    %files_load = wildcardsearch(rootdir, searchstr_load_cells,true);
    files_log = wildcardsearch(rootdir, searchstr_log,true);
    files_cam = wildcardsearch(rootdir, searchstr_cam,true);
    %files_water = wildcardsearch(rootdir, searchstr_water_pos,true);

    files_temp = wildcardsearch(tempdir, searchstr_temperature_log,true);
    files_temp_block = wildcardsearch(tempdir, searchstr_tempBlocks,true);
    files_tempTecBG = wildcardsearch(tempdir, searchstr_actual_tempBG,true);
    files_tempTecCB = wildcardsearch(tempdir, searchstr_actual_tempCB,true);


    %% READ LOG
    % read log file and write on it
    %read_log = [];
    read_log_all = [];
    %read_paws_all = [];
    read_cam = [];
    %read_water = [];
    ind_last_trial_available_tmp = [];
    ind_first_trial_available_tmp = [];
    n_logs = size(files_log,1);

    for i=1:n_logs
        % read water position -------------------
        %read_water_temp = csvread(char(files_water(i,1)));
        %read_water = cat(1,read_water,read_water_temp);

        % read cam ------------------------------
        if (sess_idx<4 && animal_idx<5)
            read_cam_temp = dlmread(char(files_cam(i,1)),',');
        else
            read_cam_temp = extract_cam_meta(char(files_cam(i,1)));
        end
        read_cam = cat(1,read_cam,read_cam_temp);

        % % read load cells ----------------------
        % temp_load = csvread(char(files_load(i,1)));
        % read_paws_all = cat(1,read_paws_all,temp_load);
        % paws_play = read_paws_all(:,2);
        % paws_time = read_paws_all(:,1);

        % read log ---------------------------------
        read_log_temp = csvread(char(files_log(i,1)));
        read_log_all = cat(1,read_log_all,read_log_temp);

        % find trials
        trial_available_tmp = find(read_log_temp(:,2)==10);

        % find trials start and end
        first_trial_available = trial_available_tmp(1);
        last_trial_available = trial_available_tmp(end);

        ind_first_trial_available_tmp = cat(1,ind_first_trial_available_tmp,...
            first_trial_available+(i-1));
        ind_last_trial_available_tmp = cat(1,ind_last_trial_available_tmp,...
            last_trial_available+(i-1));
        % read log only full trials
        % read_log = cat(1,read_log,...
        %     read_log_temp(1:last_trial_available,:),...
        %     zeros(1,2));
    end

    ind_last_trial_available = cumsum(ind_last_trial_available_tmp);
    if size(files_log,1)>1
        ind_first_trial_available = ind_first_trial_available_tmp+...
            cat(1,0,ind_last_trial_available(1:end-1));
    else
        ind_first_trial_available = ind_first_trial_available_tmp;
    end


    % logs
    logs = read_log_all(:,2);
    sess_start_ind = find(logs==1001); sess_start_ind = sess_start_ind(1);
    timelog = read_log_all(:,1);
    timelog(timelog<0)=nan;
    session_duration = read_log_all(end-1,1)-read_log_all(sess_start_ind,1); % in sec


    %% TEMPERATURE ---------------------------------------------------
    % Temp log - handle multiple files
    read_temperature = [];
    for f = 1:size(files_temp, 1)
        read_temperature = cat(1, read_temperature, dlmread(char(files_temp(f,1)), ','));
    end

    if ~isempty(files_temp_block)
        temperature_blocks = [];
        for f = 1:size(files_temp_block, 1)
            temperature_blocks = cat(1, temperature_blocks, dlmread(char(files_temp_block(f,1)), ' '));
        end
        temp_change_ind = find(read_temperature(:,2)==1);
        n_blocks = length(temp_change_ind);
        actual_blocks = cat(2,...
            read_temperature(temp_change_ind,1),temperature_blocks(1:n_blocks,:));

        if sum(actual_blocks(:,1))==0
            flag_no_timestampTemp=true;
        else
            flag_no_timestampTemp=false;
        end
    end

    % Actual Temperature - handle multiple files
    actual_TempBG = [];
    for f = 1:size(files_tempTecBG, 1)
        actual_TempBG = cat(1, actual_TempBG, extract_actual_temp(files_tempTecBG(f,:)));
    end

    actual_TempCB = [];
    for f = 1:size(files_tempTecCB, 1)
        actual_TempCB = cat(1, actual_TempCB, extract_actual_temp(files_tempTecCB(f,:)));
    end

    % figure
    % subplot(121)
    % plot(actual_TempBG(:,1),actual_TempCB(:,1))
    % subplot(122)
    % plot(actual_TempBG(:,3),actual_TempCB(:,3))

    %% Get blocks timestamps - fully automatic
    tsp_BG_base = find_block_timestamp(actual_TempBG, [34 39]);
    tsp_BG_warm = find_block_timestamp(actual_TempBG, [38 55]);
    tsp_BG_cool = find_block_timestamp(actual_TempBG, [11  32]);
    tsp_BG_cold = find_block_timestamp(actual_TempBG, [0  10]);

    tsp_CB_base = find_block_timestamp(actual_TempCB, [34 39]);
    tsp_CB_warm = find_block_timestamp(actual_TempCB, [38 55]);
    tsp_CB_cool = find_block_timestamp(actual_TempCB, [13  32]);
    tsp_CB_cold = find_block_timestamp(actual_TempCB, [0  12]);

    % Patek tests
    % tsp_CB_base = find_block_timestamp(actual_TempCB, [34 39]);
    % tsp_CB_warm = find_block_timestamp(actual_TempCB, [38 75]);
    % tsp_CB_cool = find_block_timestamp(actual_TempCB, [3  32]);
    % tsp_CB_cold = find_block_timestamp(actual_TempCB, [-10  5]);

    figure
    b = plot(actual_TempBG(:,1), actual_TempBG(:,2), 'k');
    hold on
    c = plot(actual_TempCB(:,1), actual_TempCB(:,2), 'color', [.7 .7 .7]);

    plot(tsp_BG_warm, (tsp_BG_warm./tsp_BG_warm)*40, '*', 'linewidth', 5, 'color', warm_clr);
    plot(tsp_BG_cool, (tsp_BG_cool./tsp_BG_cool)*32, '*', 'linewidth', 5, 'color', cool_clr);
    plot(tsp_BG_cold, (tsp_BG_cold./tsp_BG_cold)*28, '*', 'linewidth', 5, 'color', cold_clr);

    plot(tsp_CB_warm, (tsp_CB_warm./tsp_CB_warm)*40, '*', 'linewidth', 5, 'color', warm_clr);
    plot(tsp_CB_cool, (tsp_CB_cool./tsp_CB_cool)*32, '*', 'linewidth', 5, 'color', cool_clr);
    plot(tsp_CB_cold, (tsp_CB_cold./tsp_CB_cold)*28, '*', 'linewidth', 5, 'color', cold_clr);

    xlim([min(actual_TempBG(:,1))+200  max(actual_TempBG(:,1))])
    xlabel('harp time (s)'); ylabel('temperature (ºC)')
    set(gca, axeOpt{:})
    legend([b,c], {'BG','CB'}, "Box", "off");
    set(gcf, 'Position', [2000, 440, 900, 400], 'color', 'w')
    saveas(gcf, fullfile(out_folder,'temperatures_TECs'), 'png');

    % Check which probe was first
    if ~isempty(tsp_CB_warm) && ~isempty(tsp_BG_warm)
        diff_CB_BG = tsp_CB_warm(1,1) - tsp_BG_warm(1,1);
        BG_first = diff_CB_BG > 0;
    else
        BG_first = true; % fallback
    end


    %% LOG INFO
    % some of this was computed above, repeated here to make sure everything
    % works smoothly even if the session crushed midway :)

    % Find relevant moments of trial
    % push/pull & trial available
    trial_available_all_ind = find(read_log_all(:,2)==10);

    % trial init, reach, iti
    trial_init_ind=find(logs==2);
    water_delivered_ind=find(logs==3);
    reached_really_ind=find(logs==31);
    ITIs_start_ind=find(logs==4);
    manual_water_ind=find(logs==300);
    all_pulls_ind = find(logs==-11 | logs==2);
    % invalid/jumped trials
    water_cleaned_ind=find(logs==30);
    reached_ind = sort(cat(1,reached_really_ind,water_cleaned_ind));
    iti_pull_ind = find(read_log_all(1:length(timelog)-1,2)==-11);
    inval_push_ind = find(read_log_all(1:length(timelog)-1,2)==-10);

    if (length(trial_available_all_ind) == length(trial_init_ind)+1)
        trial_available_ind = trial_available_all_ind(1:end-1);
    else
        trial_available_ind = trial_available_all_ind;
    end
    % remove incomplete trials
    trial_available_to_start_ind = setdiff(trial_available_all_ind,ind_last_trial_available);
    end_prev_trial_ind = setdiff(trial_available_all_ind,ind_first_trial_available);


    % Nr of trials
    nr_trials = length(reached_ind);
    trials_vec = 1:nr_trials;
    nr_ITIs = length(ITIs_start_ind);

    % Nr of invalid attempts
    nr_inval_push = length(inval_push_ind);
    nr_iti_pull = length(iti_pull_ind);

    % Count of manual before init
    count_manual_before_init = length(find(logs(trial_init_ind-1)==300))+...
        length(find(logs(trial_init_ind-2)==300));


    %% Find trial available and trial init within blocks
    % Time of...
    trial_available_time = timelog(trial_available_ind);
    init_time = timelog(trial_init_ind);
    water_delivery_time = timelog(water_delivered_ind);
    reach_time = timelog(reached_ind);
    ITI_time = timelog(ITIs_start_ind);
    invalPush_time = timelog(inval_push_ind);
    itiPull_time = timelog(iti_pull_ind);
    all_Pulls_times = timelog(all_pulls_ind);% REMOVE EARLY ITI PULLS

    % Time to...
    timeto_init = init_time-trial_available_time;
    if length(init_time)>length(ITI_time)
        timeto_iti = init_time(2:end-1)-ITI_time(1:end-1);
    else
        timeto_iti = init_time(2:end)-ITI_time(1:end-1);
    end
    if length(reach_time)<length(init_time)
        init_time=init_time(1:end-1);
    end
    timeto_reach = reach_time-init_time;
    % Only keep pulls that happened AFTER the very first ITI
    valid_itiPull_time = itiPull_time(itiPull_time >= min(ITI_time));
    timeto_ITIpull = arrayfun(@(p) p - max(ITI_time(ITI_time < p)), valid_itiPull_time);

    timeto_ITIpull_clean = timeto_ITIpull(timeto_ITIpull>threshold_ITI);
    timeto_every_pull = cat(1,timeto_ITIpull_clean,timeto_iti);
    timeto_first_pull = arrayfun(@(s) min([all_Pulls_times(all_Pulls_times > s + threshold_ITI); NaN]) - s, ITI_time);
    timeto_every_pull_noClean = cat(1,timeto_ITIpull,timeto_iti);

    pulls_timeto.timeto_init = timeto_init;
    pulls_timeto.timeto_iti = timeto_iti;
    pulls_timeto.timeto_reach = timeto_reach;
    pulls_timeto.timeto_first_pull = timeto_first_pull;
    pulls_timeto.timeto_every_pull = timeto_every_pull;
    pulls_timeto.timeto_every_pull_noClean = timeto_every_pull_noClean;

    % Distribution of all interesting durations
    norm = 'count';
    bw =.2;
    figure
    subplot(231)
    histogram(timeto_ITIpull, 'BinWidth', bw, 'FaceColor', [.9 .9 .9], 'FaceAlpha', 0.5);
    hold on
    histogram(timeto_ITIpull_clean, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
    xlabel('time from iti to pull within iti (s)')
    ylabel(norm)
    set(gca,axeOpt{:})
    xlim([-.5 6])

    subplot(232)
    histogram(timeto_iti, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
    xlabel('time from iti start to valid pull (s)')
    xlim([4.5 12])
    set(gca,axeOpt{:})

    subplot(233)
    histogram(timeto_every_pull_noClean, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
    xlabel('time from iti to every pull (s)')
    set(gca,axeOpt{:})
    xlim([0 12])

    subplot(236)
    histogram(timeto_first_pull, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
    xlabel(sprintf('time to first pull withouts pulls < %i s (s)',threshold_ITI))
    %ylabel(norm)
    xlim([0 12])
    set(gca,axeOpt{:})

    subplot(235)
    histogram(timeto_init, 'BinWidth', bw, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
    xlabel('time to init from available (s)')
    %ylabel(norm)
    xlim([-.5 8])
    set(gca,axeOpt{:})

    subplot(234)
    histogram(timeto_reach, 'BinWidth', bw/2, 'FaceColor', [.5 .5 .5], 'FaceAlpha', 0.5);
    xlabel('time to reach from init (s)')
    ylabel(norm)
    xlim([-.5 3])
    set(gca,axeOpt{:})

    set(gcf,'Position',[2115         220        1257         682],'color','w')
    sgtitle(sprintf('Time distributions - %s, %s', session, mouse), 'FontWeight', 'bold', 'FontSize', 12, 'Interpreter','none');

    saveas(gcf,fullfile(out_folder,'distributions_init_times'),'png');

    %% TEMPERATURE
    abs_time_first = ITI_time(:)' + timeto_first_pull(:)';

    clean_ITIpull_times = itiPull_time(timeto_ITIpull > threshold_ITI);
    abs_time_every = cat(1, clean_ITIpull_times(:), init_time(2:end));
    abs_time_every_noClean = cat(1, itiPull_time(:), init_time(2:end));

    % Define "Pure Base" helper function <---
    % This checks that a timepoint is within BOTH the BG base and CB base blocks!
    is_pure_base = @(t) any(t(:)' > tsp_BG_base(:,1) & t(:)' < tsp_BG_base(:,2), 1) & ...
        any(t(:)' > tsp_CB_base(:,1) & t(:)' < tsp_CB_base(:,2), 1);

    % --- BG BASE --- (Now strictly requires both probes to be at ~36ºC)
    BG_base.every_pull_idx = is_pure_base(abs_time_every); % <-- applied here
    if length(BG_base.every_pull_idx)>length(timeto_every_pull)
        BG_base.every_pull_idx = BG_base.every_pull_idx(1:end-1);
    end
    BG_base.timeto_every_pull = timeto_every_pull(BG_base.every_pull_idx);

    % BG
    BG_base.timstamps = tsp_BG_base;
    BG_base.trial_init_idx = is_pure_base(init_time);          % <-- applied here
    BG_base.trial_iti_idx = is_pure_base(init_time(2:end));    % <-- applied here
    BG_base.trial_reach_idx = is_pure_base(reach_time);        % <-- applied here
    if length(BG_base.trial_iti_idx)>length(timeto_iti)
        BG_base.trial_iti_idx = BG_base.trial_iti_idx(1:end-1);
    end
    BG_base.timeto_init = timeto_init(BG_base.trial_init_idx);
    BG_base.timeto_iti = timeto_iti(BG_base.trial_iti_idx);
    BG_base.timeto_reach = timeto_reach(BG_base.trial_reach_idx);
    BG_base.first_pull_idx = is_pure_base(abs_time_first);     % <-- applied here
    BG_base.timeto_first_pull = timeto_first_pull(BG_base.first_pull_idx);
    BG_base.every_pull_idx = is_pure_base(abs_time_every);     % <-- applied here
    if length(BG_base.every_pull_idx)>length(timeto_every_pull)
        BG_base.every_pull_idx = BG_base.every_pull_idx(1:end-1);
    end
    BG_base.timeto_every_pull = timeto_every_pull(BG_base.every_pull_idx);
    BG_warm.timstamps = tsp_BG_warm;
    BG_warm.trial_init_idx = any(init_time(:)' > tsp_BG_warm(:,1) & init_time(:)' < tsp_BG_warm(:,2), 1);
    BG_warm.trial_iti_idx = any(init_time(2:end)' > tsp_BG_warm(:,1) & init_time(2:end)' < tsp_BG_warm(:,2), 1);
    BG_warm.trial_reach_idx = any(reach_time(:)' > tsp_BG_warm(:,1) & reach_time(:)' < tsp_BG_warm(:,2), 1);
    BG_warm.timeto_init = timeto_init(BG_warm.trial_init_idx);
    BG_warm.timeto_iti = timeto_iti(BG_warm.trial_iti_idx);
    BG_warm.timeto_reach = timeto_reach(BG_warm.trial_reach_idx);
    BG_warm.first_pull_idx = any(abs_time_first > tsp_BG_warm(:,1) & abs_time_first < tsp_BG_warm(:,2), 1);
    BG_warm.timeto_first_pull = timeto_first_pull(BG_warm.first_pull_idx);
    BG_warm.every_pull_idx = any(abs_time_every(:)' > tsp_BG_warm(:,1) & abs_time_every(:)' < tsp_BG_warm(:,2), 1);
    BG_warm.timeto_every_pull = timeto_every_pull(BG_warm.every_pull_idx);

    BG_cool.timstamps = tsp_BG_cool;
    BG_cool.trial_init_idx = any(init_time(:)' > tsp_BG_cool(:,1) & init_time(:)' < tsp_BG_cool(:,2), 1);
    BG_cool.trial_iti_idx = any(init_time(2:end)' > tsp_BG_cool(:,1) & init_time(2:end)' < tsp_BG_cool(:,2), 1);
    BG_cool.trial_reach_idx = any(reach_time(:)' > tsp_BG_cool(:,1) & reach_time(:)' < tsp_BG_cool(:,2), 1);
    BG_cool.timeto_init = timeto_init(BG_cool.trial_init_idx);
    BG_cool.timeto_iti = timeto_iti(BG_cool.trial_iti_idx);
    BG_cool.timeto_reach = timeto_reach(BG_cool.trial_reach_idx);
    BG_cool.first_pull_idx = any(abs_time_first > tsp_BG_cool(:,1) & abs_time_first < tsp_BG_cool(:,2), 1);
    BG_cool.timeto_first_pull = timeto_first_pull(BG_cool.first_pull_idx);
    BG_cool.every_pull_idx = any(abs_time_every(:)' > tsp_BG_cool(:,1) & abs_time_every(:)' < tsp_BG_cool(:,2), 1);
    BG_cool.timeto_every_pull = timeto_every_pull(BG_cool.every_pull_idx);

    BG_cold.timstamps = tsp_BG_cold;
    BG_cold.trial_init_idx = any(init_time(:)' > tsp_BG_cold(:,1) & init_time(:)' < tsp_BG_cold(:,2), 1);
    BG_cold.trial_iti_idx = any(init_time(2:end)' > tsp_BG_cold(:,1) & init_time(2:end)' < tsp_BG_cold(:,2), 1);
    if length(BG_cold.trial_iti_idx)>length(timeto_iti)
        BG_cold.trial_iti_idx = BG_cold.trial_iti_idx(1:end-1);
    end
    if length(BG_cold.trial_init_idx)>length(timeto_iti)
        BG_cold.trial_init_idx = BG_cold.trial_init_idx(1:end-1);
    end
    BG_cold.trial_reach_idx = any(reach_time(:)' > tsp_BG_cold(:,1) & reach_time(:)' < tsp_BG_cold(:,2), 1);
    BG_cold.timeto_init = timeto_init(BG_cold.trial_init_idx);
    BG_cold.timeto_iti = timeto_iti(BG_cold.trial_init_idx);
    BG_cold.timeto_iti = timeto_iti(BG_cold.trial_iti_idx);
    BG_cold.timeto_reach = timeto_reach(BG_cold.trial_reach_idx);
    BG_cold.first_pull_idx = any(abs_time_first > tsp_BG_cold(:,1) & abs_time_first < tsp_BG_cold(:,2), 1);
    BG_cold.timeto_first_pull = timeto_first_pull(BG_cold.first_pull_idx);
    BG_cold.every_pull_idx = any(abs_time_every(:)' > tsp_BG_cold(:,1) & abs_time_every(:)' < tsp_BG_cold(:,2), 1);
    BG_cold.timeto_every_pull = timeto_every_pull(BG_cold.every_pull_idx);

    % CB
    % --- CB BASE --- (Now strictly requires both probes to be at ~36ºC)
    CB_base.timstamps = tsp_CB_base;
    CB_base.trial_init_idx = is_pure_base(init_time);
    CB_base.trial_iti_idx = is_pure_base(init_time(2:end));
    if length(CB_base.trial_iti_idx)>length(timeto_iti)
        CB_base.trial_iti_idx = CB_base.trial_iti_idx(1:end-1);
    end
    CB_base.trial_reach_idx = is_pure_base(reach_time);
    CB_base.timeto_init = timeto_init(CB_base.trial_init_idx);
    CB_base.timeto_iti = timeto_iti(CB_base.trial_iti_idx);
    CB_base.timeto_reach = timeto_reach(CB_base.trial_reach_idx);
    CB_base.first_pull_idx = is_pure_base(abs_time_first);
    CB_base.timeto_first_pull = timeto_first_pull(CB_base.first_pull_idx);
    CB_base.every_pull_idx = is_pure_base(abs_time_every);
    if length(CB_base.every_pull_idx)>length(timeto_every_pull)
        CB_base.every_pull_idx = CB_base.every_pull_idx(1:end-1);
    end
    CB_base.timeto_every_pull = timeto_every_pull(CB_base.every_pull_idx);

    CB_warm.timstamps = tsp_CB_warm;
    CB_warm.trial_init_idx = any(init_time(:)' > tsp_CB_warm(:,1) & init_time(:)' < tsp_CB_warm(:,2), 1);
    CB_warm.trial_iti_idx = any(init_time(2:end)' > tsp_CB_warm(:,1) & init_time(2:end)' < tsp_CB_warm(:,2), 1);
    if length(CB_warm.trial_iti_idx)>length(timeto_iti)
        CB_warm.trial_iti_idx = CB_warm.trial_iti_idx(1:end-1);
    end
    CB_warm.trial_reach_idx = any(reach_time(:)' > tsp_CB_warm(:,1) & reach_time(:)' < tsp_CB_warm(:,2), 1);
    CB_warm.timeto_init = timeto_init(CB_warm.trial_init_idx);
    CB_warm.timeto_iti = timeto_iti(CB_warm.trial_iti_idx);
    CB_warm.timeto_reach = timeto_reach(CB_warm.trial_reach_idx);
    CB_warm.first_pull_idx = any(abs_time_first > tsp_CB_warm(:,1) & abs_time_first < tsp_CB_warm(:,2), 1);
    CB_warm.timeto_first_pull = timeto_first_pull(CB_warm.first_pull_idx);
    CB_warm.every_pull_idx = any(abs_time_every(:)' > tsp_CB_warm(:,1) & abs_time_every(:)' < tsp_CB_warm(:,2), 1);
    if length(CB_warm.every_pull_idx)>length(timeto_every_pull)
        CB_warm.every_pull_idx = CB_warm.every_pull_idx(1:end-1);
    end
    CB_warm.timeto_every_pull = timeto_every_pull(CB_warm.every_pull_idx);

    CB_cool.timstamps = tsp_CB_cool;
    CB_cool.trial_init_idx = any(init_time(:)' > tsp_CB_cool(:,1) & init_time(:)' < tsp_CB_cool(:,2), 1);
    CB_cool.trial_iti_idx = any(init_time(2:end)' > tsp_CB_cool(:,1) & init_time(2:end)' < tsp_CB_cool(:,2), 1);
    CB_cool.trial_reach_idx = any(reach_time(:)' > tsp_CB_cool(:,1) & reach_time(:)' < tsp_CB_cool(:,2), 1);
    CB_cool.timeto_init = timeto_init(CB_cool.trial_init_idx);
    CB_cool.timeto_iti = timeto_iti(CB_cool.trial_iti_idx);
    CB_cool.timeto_reach = timeto_reach(CB_cool.trial_reach_idx);
    CB_cool.first_pull_idx = any(abs_time_first > tsp_CB_cool(:,1) & abs_time_first < tsp_CB_cool(:,2), 1);
    CB_cool.timeto_first_pull = timeto_first_pull(CB_cool.first_pull_idx);
    CB_cool.every_pull_idx = any(abs_time_every(:)' > tsp_CB_cool(:,1) & abs_time_every(:)' < tsp_CB_cool(:,2), 1);
    CB_cool.timeto_every_pull = timeto_every_pull(CB_cool.every_pull_idx);

    CB_cold.timstamps = tsp_CB_cold;
    CB_cold.trial_init_idx = any(init_time(:)' > tsp_CB_cold(:,1) & init_time(:)' < tsp_CB_cold(:,2), 1);
    CB_cold.trial_iti_idx = any(init_time(2:end)' > tsp_CB_cold(:,1) & init_time(2:end)' < tsp_CB_cold(:,2), 1);
    CB_cold.trial_reach_idx = any(reach_time(:)' > tsp_CB_cold(:,1) & reach_time(:)' < tsp_CB_cold(:,2), 1);
    CB_cold.timeto_init = timeto_init(CB_cold.trial_init_idx);
    CB_cold.timeto_iti = timeto_iti(CB_cold.trial_iti_idx);
    CB_cold.timeto_reach = timeto_reach(CB_cold.trial_reach_idx);
    CB_cold.first_pull_idx = any(abs_time_first > tsp_CB_cold(:,1) & abs_time_first < tsp_CB_cold(:,2), 1);
    CB_cold.timeto_first_pull = timeto_first_pull(CB_cold.first_pull_idx);
    CB_cold.every_pull_idx = any(abs_time_every(:)' > tsp_CB_cold(:,1) & abs_time_every(:)' < tsp_CB_cold(:,2), 1);
    CB_cold.timeto_every_pull = timeto_every_pull(CB_cold.every_pull_idx);


    %% Convolve pulls to have rates
    bin_width = 0.05; % e.g., 50 ms bins
    max_time = 15;    % look at the first 15 seconds of each trial
    sig_pk = 1;
    k = gausskernel('sig',sig_pk,'binwidth',bin_width);
    bin_edges = 0:bin_width:max_time;
    nr_trials = length(ITI_time);

    % Initialize count matrices
    bin_counts_every = zeros(length(bin_edges)-1, nr_trials);
    bin_counts_every_noClean = zeros(length(bin_edges)-1, nr_trials);
    bin_counts_first = zeros(length(bin_edges)-1, nr_trials);

    % Loop through trials to bin the events
    for tt = 1:nr_trials
        % --- EVERY PULL ---
        if tt < nr_trials
            next_iti = ITI_time(tt+1);
        else
            next_iti = ITI_time(tt) + max_time;
        end

        % Find the times of pulls that occurred during THIS trial
        pulls_this_trial_abs = abs_time_every(abs_time_every >= ITI_time(tt) & abs_time_every < next_iti);
        pulls_this_trial_rel = pulls_this_trial_abs - ITI_time(tt);
        bin_counts_every(:, tt) = histcounts(pulls_this_trial_rel, bin_edges);

        % Not cleaned
        pulls_this_trial_abs_noClean = abs_time_every_noClean(abs_time_every_noClean >= ITI_time(tt) & abs_time_every_noClean < next_iti);
        pulls_this_trial_rel_noClean = pulls_this_trial_abs_noClean - ITI_time(tt);
        bin_counts_every_noClean(:, tt) = histcounts(pulls_this_trial_rel_noClean, bin_edges);


        % --- FIRST PULL ---
        if ~isnan(timeto_first_pull(tt))
            bin_counts_first(:, tt) = histcounts(timeto_first_pull(tt), bin_edges);
        end
    end

    % Convolve with your Gaussian kernel
    pull_rates_every = conv2(k.pdf, 1, bin_counts_every ./ bin_width, "same");
    pull_rates_first = conv2(k.pdf, 1, bin_counts_first ./ bin_width, "same");

    % Check pulls
    figure('Position', [2000, 450, 1300, 400],'color','w')
    subplot(131), imagesc(bin_counts_every'); axis square; title('all pulls'); axis off;
    subplot(132), imagesc(bin_counts_every_noClean'); axis square; title('all pulls no clean'); axis off;
    subplot(133), imagesc(bin_counts_first'); axis square; title('first pull');  axis off; colormap("gray")
    saveas(gcf,fullfile(out_folder,'binned_pulls'),'png');

    %% Figure
    % Set up axes, limits, and colors

    valid_time_bins = size(pull_rates_every, 1);
    time_axis = linspace(bin_edges(1), bin_edges(end), valid_time_bins);
    nr_trials = size(pull_rates_every, 2);
    trial_axis = 1:nr_trials;
    x_lim_val = [0, time_axis(end) * 1.2];

    % Colors
    base_bg_clr = [0, 0, 0];       % Black for BG Base
    base_cb_clr = [0.4, 0.4, 0.4]; % Grey for CB Base
    warm_clr = [139,0,0]./256;
    cool_clr = [0,139,139]./256;
    cold_clr = [0,255,255]./256;

    % For the heatmaps
    max_rate_every = max(pull_rates_every(:));
    max_rate_first = max(pull_rates_first(:));


    figure('Position', [2500, 100, 1000, 800],'color','w'); % Make figure larger to fit all panels

    % Package conditions for a clean loop
    bg_indices = {BG_base.first_pull_idx, BG_warm.first_pull_idx, BG_cool.first_pull_idx, BG_cold.first_pull_idx};
    cb_indices = {CB_base.first_pull_idx, CB_warm.first_pull_idx, CB_cool.first_pull_idx, CB_cold.first_pull_idx};
    cond_names = {'Base', 'Warm', 'Cool', 'Cold'};
    bg_colors = {base_bg_clr, warm_clr, cool_clr, cold_clr};
    cb_colors = {base_cb_clr, warm_clr, cool_clr, cold_clr};

    % =========================================================================
    % --- ROW 1: BG MEANS ---
    % =========================================================================
    % Col 1: Every Pull
    subplot(4, 2, 1);
    hold on;
    for i = 1:4
        if any(bg_indices{i}) % Safe check in case a condition is missing trials
            % 1. Calculate the mean curve
            curve = mean(pull_rates_every(:, bg_indices{i}), 2, 'omitnan');

            % 2. Plot the curve
            plot(time_axis, curve, 'Color', bg_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

            % 3. Find the peak and draw the vertical line
            [max_val, max_idx] = max(curve);
            if max_val > 0 % Ensure the curve isn't completely flat
                xline(time_axis(max_idx), '--', 'Color', bg_colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    title('BG Average: Every Pull');
    ylabel('rate (Hz)');
    xlim(x_lim_val);
    set(gca, 'TickDir', 'out');
    set(gca,axeOpt{:})

    % Col 2: First Pull
    subplot(4, 2, 2);
    hold on;
    for i = 1:4
        if any(bg_indices{i})
            curve = mean(pull_rates_first(:, bg_indices{i}), 2, 'omitnan');
            plot(time_axis, curve, 'Color', bg_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

            [max_val, max_idx] = max(curve);
            if max_val > 0
                xline(time_axis(max_idx), '--', 'Color', bg_colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    title('BG Average: First Pull Only');
    xlim(x_lim_val);
    legend('Location', 'northeast', 'Box', 'off');
    set(gca,axeOpt{:})

    % =========================================================================
    % --- ROW 2: CB MEANS ---
    % =========================================================================
    % Col 1: Every Pull
    subplot(4, 2, 3);
    hold on;
    for i = 1:4
        if any(cb_indices{i})
            curve = mean(pull_rates_every(:, cb_indices{i}), 2, 'omitnan');
            plot(time_axis, curve, 'Color', cb_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

            [max_val, max_idx] = max(curve);
            if max_val > 0
                xline(time_axis(max_idx), '--', 'Color', cb_colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    title('CB Average: Every Pull');
    ylabel('rate (Hz)');
    xlim(x_lim_val);
    set(gca, 'TickDir', 'out');
    set(gca,axeOpt{:})

    % Col 2: First Pull
    subplot(4, 2, 4);
    hold on;
    for i = 1:4
        if any(cb_indices{i})
            curve = mean(pull_rates_first(:, cb_indices{i}), 2, 'omitnan');
            plot(time_axis, curve, 'Color', cb_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});

            [max_val, max_idx] = max(curve);
            if max_val > 0
                xline(time_axis(max_idx), '--', 'Color', cb_colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    title('CB Average: First Pull Only');
    xlim(x_lim_val);
    set(gca,axeOpt{:});
    % =========================================================================
    % --- ROWS 3 & 4: HEATMAPS ---
    % =========================================================================
    % Col 1: Heatmap Every Pull (Spans slots 5 and 7)
    subplot(4, 2, [5, 7]);
    imagesc(time_axis, trial_axis, pull_rates_every');
    %colorbar;
    clim([0 max_rate_every]);
    xlabel('time from ITI start (s)');
    ylabel('trial Number');
    set(gca, 'YDir', 'normal', 'TickDir', 'out');
    hold on;
    xlim(x_lim_val);

    % Col 2: Heatmap First Pull (Spans slots 6 and 8)
    subplot(4, 2, [6, 8]);
    imagesc(time_axis, trial_axis, pull_rates_first');
    colormap('bone');
    %colorbar;
    clim([0 max_rate_first]);
    xlabel('time from ITI start (s)');
    ylabel('trial Number');
    set(gca, 'YDir', 'normal', 'TickDir', 'out');
    set(gca,axeOpt{:})
    hold on;
    xlim(x_lim_val);

    % % =========================================================================
    % % --- HEATMAP RECTANGLES AND LABELS ---
    % % =========================================================================
    line_x = time_axis(end) * 1.03;
    box_w = time_axis(end) * 1.06;
    text_x = time_axis(end) * 1.12;

    temp_indices = {BG_warm.first_pull_idx, BG_cool.first_pull_idx, BG_cold.first_pull_idx, ...
        CB_warm.first_pull_idx, CB_cool.first_pull_idx, CB_cold.first_pull_idx};
    temp_colors = {warm_clr, cool_clr, cold_clr, warm_clr, cool_clr, cold_clr};

    % 1. Find the blocks dynamically (solves the sequence issue!)
    bg_manip = BG_warm.first_pull_idx | BG_cool.first_pull_idx | BG_cold.first_pull_idx;
    cb_manip = CB_warm.first_pull_idx | CB_cool.first_pull_idx | CB_cold.first_pull_idx;

    block_id = nan(1, length(bg_manip));
    block_id(bg_manip) = 1;
    block_id(cb_manip) = 2;
    if all(isnan(block_id)) % Fallback for base-only
        block_id(BG_base.first_pull_idx) = 1;
        block_id(CB_base.first_pull_idx) = 2;
    end
    block_id = fillmissing(block_id, 'nearest'); % Splits baseline overlaps perfectly


    % Apply to both heatmaps (subplot indices 5 and 6)
    heatmap_subplots = {[5, 7], [6, 8]};
    for sp = 1:2
        subplot(4, 2, heatmap_subplots{sp});

        % Draw Temperature Lines
        for c = 1:length(temp_indices)
            idx = temp_indices{c};
            if any(idx)
                starts = find(diff([0, idx, 0]) == 1);
                ends = find(diff([0, idx, 0]) == -1) - 1;
                for b = 1:length(starts)
                    plot([line_x line_x], [starts(b)-0.5, ends(b)+0.5], 'Color', temp_colors{c}, 'LineWidth', 6);
                end
            end
        end

        % Draw BG Rectangles and Text (Handles ANY order or multiple blocks)
        bg_mask = (block_id == 1);
        if any(bg_mask)
            starts = find(diff([0, bg_mask, 0]) == 1);
            ends = find(diff([0, bg_mask, 0]) == -1) - 1;
            for b = 1:length(starts)
                rectangle('Position', [0, starts(b)-0.5, box_w, ends(b)-starts(b)+1], 'EdgeColor', 'k', 'LineWidth', 1.5);
                text(text_x, mean([starts(b), ends(b)]), 'BG', 'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 'k');
            end
        end

        % Draw CB Rectangles and Text (Handles ANY order or multiple blocks)
        cb_mask = (block_id == 2);
        if any(cb_mask)
            starts = find(diff([0, cb_mask, 0]) == 1);
            ends = find(diff([0, cb_mask, 0]) == -1) - 1;
            for b = 1:length(starts)
                rectangle('Position', [0, starts(b)-0.5, box_w, ends(b)-starts(b)+1], 'EdgeColor', [.4 .4 .4], 'LineWidth', 1.5);
                text(text_x, mean([starts(b), ends(b)]), 'CB', 'Rotation', -90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'FontSize', 12, 'Color', [.4 .4 .4]);
            end
        end

        set(gca,axeOpt{:})
    end

    %sgtitle('Time to Reach by Condition', 'FontWeight', 'bold', 'FontSize', 16);

    sgtitle('Pull rates by condition and region', 'FontWeight', 'bold', 'FontSize', 12);
    saveas(gcf,fullfile(out_folder,'pull_rates'),'png');
    print(gcf, fullfile(out_folder, ['pull_rates','.pdf']), '-dpdf', '-painters');


    %% TIME TO REACH
    % Define new bins strictly for 0 to 5 seconds
    bin_width = 0.05;
    max_time_reach = 5;
    bin_edges_reach = -1:bin_width:max_time_reach;
    nr_trials_reach = length(timeto_reach);
    sig_pk_r = .3;
    kr = gausskernel('sig',sig_pk_r,'binwidth',bin_width);
    bin_edges = 0:bin_width:max_time;
    nr_trials = length(ITI_time);

    %  Bin the reach latencies
    bin_counts_reach = zeros(length(bin_edges_reach)-1, nr_trials_reach);
    for tt = 1:nr_trials_reach
        % Only include valid reaches that happen within our 5-second window
        if ~isnan(timeto_reach(tt)) && timeto_reach(tt) >= 0 && timeto_reach(tt) <= max_time_reach
            bin_counts_reach(:, tt) = histcounts(timeto_reach(tt), bin_edges_reach);
        end
    end

    % Convolve to get the smooth rates
    reach_rates = conv2(kr.pdf, 1, bin_counts_reach ./ bin_width, "same");

    % Figure Reach time
    % Axes setup
    valid_time_bins_reach = size(reach_rates, 1);
    time_axis_reach = linspace(bin_edges_reach(1), bin_edges_reach(end), valid_time_bins_reach);
    nr_trials_reach = size(reach_rates, 2);
    trial_axis_reaches = 1:nr_trials_reach;

    %% Figure Reach time
    % =========================================================================
    % --- SETUP & COLORS ---
    % ========================================================================

    cond_names = {'Base', 'Warm', 'Cool', 'Cold'};
    bg_colors = {base_bg_clr, warm_clr, cool_clr, cold_clr};
    cb_colors = {base_cb_clr, warm_clr, cool_clr, cold_clr};

    bg_reach_idx = {BG_base.trial_reach_idx, BG_warm.trial_reach_idx, BG_cool.trial_reach_idx, BG_cold.trial_reach_idx};
    cb_reach_idx = {CB_base.trial_reach_idx, CB_warm.trial_reach_idx, CB_cool.trial_reach_idx, CB_cold.trial_reach_idx};

    max_rate_reach = max(reach_rates(:));
    x_lim_val = [0, time_axis_reach(end) * 1.25]; % Extra room for text labels

    figure('Position', [2000, 100, 500, 800],'color','w'); % Narrower figure for single column

    % =========================================================================
    % --- ROW 1: BG MEANS ---
    % =========================================================================
    subplot(4, 1, 1); hold on;
    for i = 1:4
        if any(bg_reach_idx{i})
            curve = mean(reach_rates(:, bg_reach_idx{i}), 2, 'omitnan');
            plot(time_axis_reach, curve, 'Color', bg_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});
            [max_val, max_idx] = max(curve);
            if max_val > 0
                xline(time_axis_reach(max_idx), '--', 'Color', bg_colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    title('BG Average: Time to Reach'); ylabel('Rate (Hz)'); xlim(x_lim_val);
    set(gca,axeOpt{:})

    legend('Location', 'northeast', 'Box', 'off'); set(gca, 'TickDir', 'out');

    % =========================================================================
    % --- ROW 2: CB MEANS ---
    % =========================================================================
    subplot(4, 1, 2); hold on;
    for i = 1:4
        if any(cb_reach_idx{i})
            curve = mean(reach_rates(:, cb_reach_idx{i}), 2, 'omitnan');
            plot(time_axis_reach, curve, 'Color', cb_colors{i}, 'LineWidth', 2, 'DisplayName', cond_names{i});
            [max_val, max_idx] = max(curve);
            if max_val > 0
                xline(time_axis_reach(max_idx), '--', 'Color', cb_colors{i}, 'LineWidth', 1.5, 'HandleVisibility', 'off');
            end
        end
    end
    title('CB Average: Time to Reach'); ylabel('Rate (Hz)'); xlim(x_lim_val); set(gca, 'TickDir', 'out');
    set(gca,axeOpt{:})

    % =========================================================================
    % --- ROWS 3 & 4: TALL HEATMAP ---
    % =========================================================================
    subplot(4, 1, [3, 4]);
    imagesc(time_axis_reach, trial_axis_reaches, reach_rates');
    colormap(gca, 'bone'); %colorbar;
    clim([0 max_rate_reach]);
    xlabel('Time from Init (s)'); ylabel('Trial Number');
    set(gca, 'YDir', 'normal', 'TickDir', 'out'); hold on; xlim(x_lim_val);
    set(gca,axeOpt{:})

    % =========================================================================
    % --- HEATMAP RECTANGLES AND LABELS (DYNAMIC SEQUENCE) ---
    % =========================================================================
    line_x = time_axis_reach(end) * 1.04;
    box_w = time_axis_reach(end) * 1.08;
    text_x = time_axis_reach(end) * 1.15;

    temp_indices = {BG_warm.trial_reach_idx, BG_cool.trial_reach_idx, BG_cold.trial_reach_idx, ...
        CB_warm.trial_reach_idx, CB_cool.trial_reach_idx, CB_cold.trial_reach_idx};
    temp_colors = {warm_clr, cool_clr, cold_clr, warm_clr, cool_clr, cold_clr};

    % 1. Find the blocks dynamically (solves the sequence issue!)
    bg_manip_reach = BG_warm.trial_reach_idx | BG_cool.trial_reach_idx | BG_cold.trial_reach_idx;
    cb_manip_reach = CB_warm.trial_reach_idx | CB_cool.trial_reach_idx | CB_cold.trial_reach_idx;

    block_id = nan(1, length(bg_manip_reach));
    block_id(bg_manip_reach) = 1;
    block_id(cb_manip_reach) = 2;
    if all(isnan(block_id)) % Fallback for base-only sessions
        block_id(BG_base.trial_reach_idx) = 1;
        block_id(CB_base.trial_reach_idx) = 2;
    end
    block_id = fillmissing(block_id, 'nearest'); % Splits baseline overlaps perfectly

    % Draw Temperature Lines
    for c = 1:length(temp_indices)
        if any(temp_indices{c})
            starts = find(diff([0, temp_indices{c}, 0]) == 1);
            ends = find(diff([0, temp_indices{c}, 0]) == -1) - 1;
            for b = 1:length(starts)
                plot([line_x line_x], [starts(b)-0.5, ends(b)+0.5], 'Color', temp_colors{c}, 'LineWidth', 6);
            end
        end
    end

    % Draw BG Rectangles & Text (Handles ANY order or multiple blocks)
    bg_mask = (block_id == 1);
    if any(bg_mask)
        starts = find(diff([0, bg_mask, 0]) == 1);
        ends = find(diff([0, bg_mask, 0]) == -1) - 1;
        for b = 1:length(starts)
            rectangle('Position', [0, starts(b)-0.5, box_w, ends(b)-starts(b)+1], 'EdgeColor', 'k', 'LineWidth', 1.5);
            text(text_x, mean([starts(b), ends(b)]), 'BG', 'Rotation', -90, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'FontSize', 12, 'Color', 'k');
        end
    end

    % Draw CB Rectangles & Text (Handles ANY order or multiple blocks)
    cb_mask = (block_id == 2);
    if any(cb_mask)
        starts = find(diff([0, cb_mask, 0]) == 1);
        ends = find(diff([0, cb_mask, 0]) == -1) - 1;
        for b = 1:length(starts)
            rectangle('Position', [0, starts(b)-0.5, box_w, ends(b)-starts(b)+1], 'EdgeColor', [.4 .4 .4], 'LineWidth', 1.5);
            text(text_x, mean([starts(b), ends(b)]), 'CB', 'Rotation', -90, 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'FontWeight', 'bold', 'FontSize', 12, 'Color', [.4 .4 .4]);
        end
    end

    sgtitle('Time to Reach by Condition', 'FontWeight', 'bold', 'FontSize', 12);
    saveas(gcf,fullfile(out_folder,'reach_rate'),'png');
    print(gcf, fullfile(out_folder, ['reach_rates','.pdf']), '-dpdf', '-painters');


    %% Check sync'ing
    syncCam = read_cam(:,3);

    % exclude jumps (bug)
    to_exclude_down = find(diff(syncCam)<-2.148E9);
    to_exclude_up = find(diff(syncCam)>2.148E9);
    to_exclude_frame = find(syncCam==0);
    syncCam(to_exclude_frame)=syncCam(to_exclude_frame-1);
    syncCam(to_exclude_down)=syncCam(to_exclude_down-1);
    syncCam(to_exclude_up)=syncCam(to_exclude_up+1);
    if (~isempty(to_exclude_down) || ~isempty(to_exclude_frame))
        new_cam_file = cat(2,syncCam,read_cam(:,2:end));
        writematrix(new_cam_file,strcat(rootdir,filesep,'new_cam_metadata.csv'), 'Delimiter', ',');
    end

    ind_newTrial_event = find((diff([0;syncCam])~=0));
    ind_newTrial_event_up = find((diff([0;syncCam])>1));
    ind_newTrial_event_down = find((diff([0;syncCam])<-1));
    time_newTrial_cam = read_cam(ind_newTrial_event,2);

    new_trial_ind=[1;find(read_log_all(:,2)==2)];
    new_reach_ind=[1;find(read_log_all(:,2)==31)];
    time_newTrial_log = read_log_all(new_trial_ind,1);
    time_newReach_log = read_log_all(new_reach_ind,1);

    %close all

    figure
    plot(syncCam); hold on
    plot(ind_newTrial_event,ones(size(ind_newTrial_event)).*max(syncCam),'*');
    hold off

    if length(time_newTrial_cam)>=length(time_newTrial_log)+2
        flag_crashed = 1;
        time_newTrial_cam_original = time_newTrial_cam;
        time_newTrial_cam = time_newTrial_cam(1:length(time_newTrial_log));
        ind_newTrial_event_original = ind_newTrial_event;
        ind_newTrial_event = ind_newTrial_event(1:length(time_newTrial_log));
        % figure
        % subplot(211), plot(diff(time_newTrial_log(2:end)));
        % subplot(212), plot(diff(ind_newTrial_event(2:end)));
    end

    if length(time_newTrial_log)==length(time_newTrial_cam)+1
        time_newTrial_log = time_newTrial_log(1:end-1);
    end

    figure
    subplot(2,2,1), plot(diff(time_newTrial_log(2:end))); title('harp');
    set(gca,axeOpt{:})
    subplot(2,2,3), plot(diff(ind_newTrial_event(2:end))); title('cam');
    set(gca,axeOpt{:})

    fi=polyfit(time_newTrial_cam(~isnan(time_newTrial_log)),...
        time_newTrial_log(~isnan(time_newTrial_log)),1);
    fff.p1=fi(1); fff.p2=fi(2);
    frames_timestamps = fff.p2+fff.p1*time_newTrial_cam;

    % Time of harp vs time of cam
    subplot(2,2,[2,4])

    plot(time_newTrial_cam(2:end)-time_newTrial_cam(2),time_newTrial_log(2:end),'-', 'LineWidth', 3); hold on
    plot(time_newTrial_cam(2:end)-time_newTrial_cam(2),time_newTrial_log(2:end),'.', 'MarkerSize',10);
    plot(time_newTrial_cam(2:end)-time_newTrial_cam(2), frames_timestamps(2:end), 'k-', 'LineWidth', 1);
    title_str = sprintf('cam-harp fit: Cam = %.3f * harp + %.3f', fff.p1, fff.p2);
    title(title_str);
    hold off
    xlabel('trial time on harp'); ylabel('trial time on cam');
    set(gca,axeOpt{:})

    set(gcf,'Position',[2309         318        1116         472],'color','w')
    saveas(gcf,fullfile(out_folder,'sync_camera'),'png');



    %% SAVE MAT FILE
    behavior.nr_trials = nr_trials;
    behavior.session_duration = session_duration;

    % inputs
    behavior.inputs.read_log_all = read_log_all;
    behavior.inputs.timelog = timelog;
    behavior.inputs.read_cam = read_cam;
    %behavior.inputs.paws_all = read_paws_all;
    behavior.inputs.read_temperature = read_temperature;

    % logs
    behavior.logs.trial_available_all_ind = trial_available_all_ind;
    behavior.logs.trial_init_ind = trial_init_ind;
    behavior.logs.inval_push_ind = inval_push_ind;
    behavior.logs.iti_pull_ind = iti_pull_ind;
    behavior.logs.reached_ind = reached_ind;
    behavior.logs.reached_really_ind = reached_really_ind;
    behavior.logs.ITIs_start_ind = ITIs_start_ind;
    behavior.logs.manual_water_ind = manual_water_ind;

    % sync
    behavior.sync.time_newTrial_log = time_newTrial_log;
    behavior.sync.time_newTrial_cam = time_newTrial_cam;

    % colrs to plot
    behavior.colors.warm_clr = warm_clr;
    behavior.colors.cool_clr = cool_clr;
    behavior.colors.cold_clr = cold_clr;
    behavior.colors.base_clr = [0 0 0];

    save(fullfile(var_folder,'log_behavior.mat'),'behavior',...
        'BG_base','BG_warm','BG_cool','BG_cold',...
        'CB_base','CB_warm','CB_cool','CB_cold',...
        'pull_rates_first','pull_rates_every','reach_rates');

end

% ---------------------------------------------------------------
%% UTILS

function read_camera = extract_cam_meta(files_cam)

% Read the table
cam_Table = readtable(char(files_cam), 'ReadVariableNames', false, 'Delimiter', ',');

col1 = cam_Table.Var1;
col2 = cam_Table.Var2;
col3 = cam_Table.Var3;

if width(cam_Table) >= 4
    % Extract the timestamp column and convert it to seconds starting from 0
    if isdatetime(cam_Table.Var4)
        dt = cam_Table.Var4;
    else
        dt = datetime(cam_Table.Var4, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSSSSSSXXX', 'TimeZone', 'UTC');
    end
    time_in_seconds = seconds(dt - dt(1));

    % Combine into a final, clean 3-column numeric matrix
    read_camera = [col1, col2, col3, time_in_seconds];

else
    read_camera = [col1, col2, col3];
end
end

function actual_Temp = extract_actual_temp(files_tempTec)

actual_Temp = [];
t_offset = 0;

for f = 1:size(files_tempTec, 1)
    % Read the table
    Temp_Tec_Table = readtable(char(files_tempTec(f,:)), 'ReadVariableNames', false, 'Delimiter', ',');

    col1 = Temp_Tec_Table.Var1;
    col2 = Temp_Tec_Table.Var2;

    % Extract the timestamp column and convert it to seconds
    if isdatetime(Temp_Tec_Table.Var3)
        dt = Temp_Tec_Table.Var3;
    else
        dt = datetime(Temp_Tec_Table.Var3, 'InputFormat', 'yyyy-MM-dd''T''HH:mm:ss.SSSSSSSXXX', 'TimeZone', 'UTC');
    end
    time_in_seconds = seconds(dt - dt(1)) + t_offset;

    % Update offset for the next file
    t_offset = time_in_seconds(end);

    actual_Temp = cat(1, actual_Temp, [col1, col2, time_in_seconds]);
end

end


function timestp_block = find_block_timestamp(actual_Temp, target_temp, options)
% find_block_timestamp  Detect stable temperature plateaus automatically.
%
%   Backward walk: extends start back along the incoming ramp
%   Forward walk:  finds the last sample before temperature starts
%                  leaving the target range (handles fast return to baseline)
%
%   Optional tweakable parameters (edit defaults below):
%     min_duration   - minimum block duration in samples (default 100)
%     stable_window  - samples used to check local stability  (default 20)
%     stable_thresh  - max std to consider signal stable (°C, default 0.15)
%     ramp_thresh    - min abs slope still considered a ramp (°C/s, default 0.005)
%     exit_window    - samples ahead to detect imminent range exit (default 30)
%     exit_frac      - fraction of exit_window allowed outside range (default 0.3)

% --- defaults ---
min_duration  = 100;
stable_window = 20;
stable_thresh = 0.15;
ramp_thresh   = 0.005;
exit_window   = 30;   % look-ahead window to detect temperature leaving
exit_frac     = 0.3;  % if >30% of next N samples leave range, stop here

temp  = actual_Temp(:, 2);
time  = actual_Temp(:, 1);
n     = length(temp);

% --- coarse mask ---
is_temp    = temp > target_temp(1) & temp < target_temp(2);
starts_raw = find(diff([0; is_temp]) ==  1);
ends_raw   = find(diff([is_temp; 0]) == -1);

% --- discard short transients ---
valid      = (ends_raw - starts_raw + 1) >= min_duration;
starts_raw = starts_raw(valid);
ends_raw   = ends_raw(valid);

if isempty(starts_raw)
    timestp_block = zeros(0, 2);
    return
end

n_blocks         = length(starts_raw);
first_timestamps = zeros(n_blocks, 1);
last_timestamps  = zeros(n_blocks, 1);

for b = 1:n_blocks
    s = starts_raw(b);
    e = ends_raw(b);

    % ----------------------------------------------------------------
    % BACKWARD WALK: step back while slope is still steep (on the ramp)
    % ----------------------------------------------------------------
    s_new = s;
    while s_new > stable_window + 1
        window_temps = temp(s_new - stable_window : s_new);
        local_slope  = abs(mean(diff(window_temps)));
        if local_slope > ramp_thresh
            s_new = s_new - 1;
        else
            break
        end
    end

    % ----------------------------------------------------------------
    % FORWARD WALK: step forward until we detect the temperature is
    % about to leave the target range (i.e. the block is ending)
    % ----------------------------------------------------------------
    e_new = e;
    while e_new < n - exit_window
        look_ahead   = temp(e_new : e_new + exit_window);
        frac_outside = mean(look_ahead < target_temp(1) | ...
            look_ahead > target_temp(2));
        if frac_outside > exit_frac
            break   % temperature is leaving — stop here
        end
        % Also stop if signal has become unstable (fast transition)
        if std(look_ahead) > stable_thresh * 3
            break
        end
        e_new = e_new + 1;
    end

    first_timestamps(b) = time(s_new);
    last_timestamps(b)  = time(e_new);
end

timestp_block = [first_timestamps, last_timestamps];
end





