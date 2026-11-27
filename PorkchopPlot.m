clc; clearvars; close all;

% =======================================================
% Load Data from Python output 
% =======================================================
data = readtable('LambertSolutionsDeltaV.csv');

% =======================================================
% Convert Julian dates into matlab serial
% =======================================================
dep_serial = datenum(datetime(data.dep_jd, 'ConvertFrom', 'juliandate'));
arr_serial = datenum(datetime(data.arr_jd, 'ConvertFrom', 'juliandate'));

%%
unique_dep = unique(dep_serial);                        % Departure dates
unique_arr = unique(arr_serial);                        % Arrival dates
[DepMesh, ArrMesh] = meshgrid(unique_dep, unique_arr);  % Re-build dep/arr matrix

% =======================================================
% Fill the Grid
% =======================================================
Z_c3 = NaN(size(DepMesh));       % [km^2/s^2] Launch characteristic energy 
Z_vinf_arr = NaN(size(DepMesh)); % [km/s] Hyperbolic arrival excess V
Z_tof = NaN(size(DepMesh));      % [days]

% Assign each trajectory result to its corresponding dep/arrival date
for i = 1:height(data) 
    col = find(unique_dep == dep_serial(i));
    row = find(unique_arr == arr_serial(i));

    % Store variables in grid
    Z_c3(row, col) = data.c3_launch(i);
    Z_vinf_arr(row, col) = data.v_inf_arrival(i);
    Z_tof(row, col) = data.tof_days(i);
    Z_deltaV(row, col) = data.total_deltaV(i);
end

% =======================================================
% Graphics settings
% =======================================================
rainbowColors = [ ...
    228,3,3;            % 1 Red
    255,0,127;          % 2 Pink
    255,127,0;          % 3 Orange
    255,225,100;          % 4 Yellow
    181,229,80;         % 5 Green
    135, 206,250;       % 6 Blue
    115, 41,130] / 255; % 7 Purple

% Contour levels
c3_levels = 8:2:50;      % [km^2/s^2] Launch C3
vinf_levels = 2:1:10;    % [km/s] Arrival v inf
tof_levels = 120:20:360; % [days]
rad_levels = 140:30:320; % [mSv] Radiation
deltaV_levels = 5:2:19;  % [km/s] Total delta V

% =========================================================================
% Define windows (window name, start date, end date)
% =========================================================================
windows = {
    '2026_Window', '01/10/2026', '15/01/2027';
    '2028_Window', '25/10/2028', '28/02/2029';
    '2030_Window', '15/11/2030', '01/07/2031';
    '2033_Window', '15/01/2033', '15/08/2033';
    '2035_Window', '29/03/2035', '15/09/2035'
};

% =========================================================================
% PLOT GENERATION LOOP
% =========================================================================
for plotIdx = 0:size(windows, 1)
    
    % New fig w/ white background
    figure('Color', 'w', 'Position', [100 100 1000 800]);
    hold on;
    
    %======================
    % Layer 1: C3 Contours
    %======================
    [~, h1] = contour(DepMesh, ArrMesh, Z_c3, c3_levels, 'LineWidth', 1);
    colormap(jet); 
    cb = colorbar; % Colour scale
    cb.FontSize = 14;
    ylabel(cb, 'Launch $C_3$, [$km^2/s^2$]', 'Interpreter', 'latex','FontSize',20);
    clim([8, 50]); % Limits of colour bar
    
    %======================
    % Layer 2: TOF (Black)
    %======================
    [C3, h3] = contour(DepMesh, ArrMesh, Z_tof, tof_levels, 'k--' , 'LineWidth', 1);
    clabel(C3, h3, 'FontSize', 12, 'LabelSpacing', 300);
    
    %======================
    % Layer 3: Arrival V_inf (Pink)
    %======================
    [C2, h2] = contour(DepMesh, ArrMesh, Z_c3, deltaV_levels, '--','Color', rainbowColors(2,:), 'LineWidth', 0.8);
    clabel(C2, h2, 'FontSize', 10, 'Color', rainbowColors(2,:));
    
    %======================
    % Define legend items
    %======================
    h_lgd = [h1, h2, h3];
    n_lgd = {'Launch $C_3$', 'Total $\Delta v$', 'Time of Flight'};

    grid on;
    xlabel('Departure Date', 'FontSize', 20, 'Interpreter', 'latex');
    ylabel('Arrival Date', 'FontSize', 20, 'Interpreter', 'latex');
    set(gca, 'FontSize', 12); 
    

    if plotIdx == 0

        %======================
        % Master plot
        %======================
        axis tight;
        xticks(datenum(datetime(2026, 1, 1):calmonths(4):datetime(2036, 1, 1))); % Dates ticks in 4-month interval
        yticks(datenum(datetime(2026, 6, 1):calmonths(4):datetime(2038, 1, 1))); % Dates ticks in 4-month interval
        datetick('x', 'mmm yyyy', 'keepticks');
        datetick('y', 'mmm yyyy', 'keepticks');
        xtickangle(90);
        
        set(gca, 'FontSize', 14)
        lgd = legend(h_lgd, n_lgd, 'Location', 'northwest', 'Interpreter', 'latex');
        exportgraphics(gca, 'Master_Porkchop.pdf', 'ContentType', 'vector');
   
    else

        %======================
        % Zoomed-in windows
        %======================

        % Retrieve name & date ranges for each interval
        win_name = windows{plotIdx, 1};
        d1 = datetime(windows{plotIdx, 2}, 'InputFormat', 'dd/MM/yyyy');
        d2 = datetime(windows{plotIdx, 3}, 'InputFormat', 'dd/MM/yyyy');
        % Define window limits
        xlim([datenum(d1), datenum(d2)]); 
        ylim([datenum(d1) + 120, datenum(d2) + 320]); % (Relative to dep date)

        % Find the maximum arrival date that has a valid C3 value
        valid_arr = ArrMesh(~isnan(Z_c3));
        max_arr = max(valid_arr);
        min_arr = min(valid_arr);
        
        
        % 2028 Window Logic (Min rad)
        if strcmp(win_name, '2028_Window')
            hStar1 = plot(datenum(datetime('27-Jan-2029')), datenum(datetime('28-May-2029')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'y', 'LineWidth', 1);
            
            h_lgd(end+1) = hStar1; n_lgd{end+1} = 'Minimum Radiation Mission';
        end

        % 2033 Window Logic (Min C3/fuel + reccomended missions)
        if strcmp(win_name, '2033_Window')
            hStar2 = plot(datenum(datetime('03-Apr-2033')), datenum(datetime('28-Sep-2033')), ...   
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'm', 'LineWidth', 1);                % Min C3
            hStar3 = plot(datenum(datetime('18-Apr-2033')), datenum(datetime('01-Oct-2033')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', rainbowColors(3,:), 'LineWidth', 1); % Reccomended #1
            hStar4 = plot(datenum(datetime('21-Apr-2033')), datenum(datetime('04-Oct-2033')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'c', 'LineWidth', 1);                % Reccomended #2
            
            h_lgd = [h_lgd, hStar2, hStar3, hStar4]; 
            n_lgd = [n_lgd, {'Minimum $C_3$ Mission', 'Recommended Mission 1', 'Recommended Mission 2'}];
            
        end

        % 2035 Window Logic (Min deltaV + reccomended missions)
        if strcmp(win_name, '2035_Window')
            hStar8 = plot(datenum(datetime('25-Jun-2035')), datenum(datetime('13-Jan-2036')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor','k' , 'LineWidth', 1); % Min deltaV
            hStar5 = plot(datenum(datetime('25-Jun-2035')), datenum(datetime('29-Nov-2035')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor','g' , 'LineWidth', 1); % Reccomended #3
            hStar6 = plot(datenum(datetime('10-Jul-2035')), datenum(datetime('14-Dec-2035')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor','r' , 'LineWidth', 1); % Reccomended #4
            hStar7 = plot(datenum(datetime('10-Jul-2035')), datenum(datetime('23-Dec-2035')), ...
                'p', 'MarkerSize', 15, 'MarkerEdgeColor', 'k', 'MarkerFaceColor','b' , 'LineWidth', 1); % Reccomended #5
            
                        
            h_lgd = [h_lgd, hStar8, hStar5, hStar6, hStar7]; 
            n_lgd = [n_lgd, {'Minimum $\Delta v$ Mission','Recommended Mission 3', 'Recommended Mission 4', 'Recommended Mission 5'}];
        end

        %===================
        % Tick Formatting
        %===================

        % Create ticks at begining and mid month
        month_starts = d1:calmonths(1):d2; month_mids = month_starts + days(15);
        all_ticks = sort([month_starts, month_mids]);
        xticks(datenum(all_ticks));
        datetick('x', 'dd-mmm-yy', 'keepticks'); 
        datetick('y', 'dd-mmm-yy', 'keeplimits');
        xtickangle(90);

        %===================
        % Legend formatting
        %===================
        set(gca, 'FontSize', 15)
        lgd = legend(h_lgd, n_lgd, 'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 15);
        lgd.LineWidth = 1.2;
        lgd.ItemTokenSize = [30, 18]; 
        
        % Legend Box & size
        currentPos = lgd.Position;
        lgd.Position = [currentPos(1) + 0.02, currentPos(2) - 0.05, currentPos(3) * 1.1, currentPos(4)];
        title(lgd, 'Mission Parameters', 'FontSize', 15);
        
        exportgraphics(gca, ['C3_', win_name, 'VF.pdf'], 'ContentType', 'vector');
    end
    hold off;
end