clear; clc; close all;

% Mice path % TO BE CHANGED BY USER!
addpath('C:\Users\Brian\Desktop\College Stuff\USC\Year 2\Fall\ASTE 583 - Space Navigation Principles and Practice\mice\src\mice');
addpath('C:\Users\Brian\Desktop\College Stuff\USC\Year 2\Fall\ASTE 583 - Space Navigation Principles and Practice\mice\lib');
addpath('C:\Users\Brian\Desktop\College Stuff\USC\Year 2\Fall\ASTE 583 - Space Navigation Principles and Practice\mice\include');

% Load DE440 ephemeris % PATH TO BE CHANGED BY USER!
cspice_furnsh('C:\Users\Brian\Desktop\College Stuff\USC\Year 2\Fall\ASTE 583 - Space Navigation Principles and Practice\mice\de440s.bsp');

% Load LEAPSECOND KERNEL % PATH TO BE CHANGED BY USER!
cspice_furnsh('C:\Users\Brian\Desktop\College Stuff\USC\Year 2\Fall\ASTE 583 - Space Navigation Principles and Practice\mice\naif0012.tls.pc');

date_et = '2025 DEC 01 00:00:00 UTC' ; % start date
ET0 = cspice_str2et(date_et); % epoch time (seconds past J2000)

% Define constants
deg2rad = pi/180;
rad2deg = 1/deg2rad;

mu_SUN = 1.32712E11;
mu_EARTH = 3.986E5;

% Define pressure in kN/m^2
pSRP = 4.54E-6*1E-3;
A_SC = 1.5;
m = 200;
R_EARTH = 6378;
w_EARTH = 7.292116E-5;
rho_r = 0.1;
phi_G0 = (10/60+43/3600)*deg2rad;
ep = (23 + 26/60 + 21.448/3600)*deg2rad;
range_rate_bias = 4.5E-4;

% Station locations (latitude, longitude)
station_1 = [35.244352, -116.889538];
station_2 = [-35.220919, 148.981267];
station_3 = [40.241355, -4.2480085];
station_4 = [-79.9, 0.1];

station_longitudes = [station_1(2), station_2(2), station_3(2), station_4(2)];
for i = 1:length(station_longitudes)
    if(station_longitudes(i) > 180)
        station_longitudes(i) = station_longitudes(i) - 360;
    end
end
station_1(2) = station_longitudes(1);
station_2(2) = station_longitudes(2);
station_3(2) = station_longitudes(3);
station_4(2) = station_longitudes(4);

X0 = [1.067657615098271e+08; 1.148772993559033e+08; -3.254409808013561e+04; -22.143352120602195; 18.814437735558638; -0.092594720038529];
n = numel(X0);
STM_0 = eye(n);
STM_0_vec = reshape(STM_0, n^2, 1);

station_ID;
t_span = linspace(0, 1209530, length(station_ID_data));
options = odeset('RelTol',1E-10,'AbsTol',1E-10);
[t, X] = ode45(@EoM, t_span, X0, options, ET0, mu_SUN, mu_EARTH, pSRP, A_SC, rho_r, m);

% Obtain X with respect to Earth
Rot_EME2000_to_EMO2000 = [1, 0, 0; 0, cos(ep), sin(ep); 0, -sin(ep), cos(ep)];
Rot_EMO2000_to_EME2000 = transpose(Rot_EME2000_to_EMO2000);
for i = 1:length(t)
    xEarth_ephemeris(i, 1:6) = cspice_spkezr('Earth',ET0+t(i), 'ECLIPJ2000', 'NONE','Sun');
    X_ALL_WRT_EARTH_EMO(i, 1:6) = X(i, 1:6) - xEarth_ephemeris(i, 1:6);
    X_ALL_WRT_EARTH_EME(i, :) = [Rot_EMO2000_to_EME2000, zeros(3, 3); zeros(3, 3), Rot_EMO2000_to_EME2000]*X_ALL_WRT_EARTH_EMO(i, :)';
end

r_s = [0; 0; R_EARTH];
station_1_observations = 0;
station_2_observations = 0;
station_3_observations = 0;
station_4_observations = 0;
for i = 1:length(t)
    % Convert the station longitude to radians for calculations in SI units
    longitude_station_1 = station_1(2)*deg2rad;
    longitude_station_2 = station_2(2)*deg2rad;
    longitude_station_3 = station_3(2)*deg2rad;
    longitude_station_4 = station_4(2)*deg2rad;

    % Obtain sidereal time of ground tracking stations by adding the values
    % of sidereal time of Greenwich with the current longitude of the
    % ground station with the rotation of the Earth
    sidereal_time_1(i) = phi_G0 + longitude_station_1 + w_EARTH*(t(i) - t(1));
    sidereal_time_2(i) = phi_G0 + longitude_station_2 + w_EARTH*(t(i) - t(1));
    sidereal_time_3(i) = phi_G0 + longitude_station_3 + w_EARTH*(t(i) - t(1));
    sidereal_time_4(i) = phi_G0 + longitude_station_4 + w_EARTH*(t(i) - t(1));

    % Latitude stays the same
    latitude_station_1(i) = station_1(1)*deg2rad;
    latitude_station_2(i) = station_2(1)*deg2rad;
    latitude_station_3(i) = station_3(1)*deg2rad;
    latitude_station_4(i) = station_4(1)*deg2rad;

    % Coordinate transformation matrices from ECI to topocentric for each
    % ground station
    R_ECI_to_h_station_1 = [sin(latitude_station_1(i))*cos(sidereal_time_1(i)),...
        sin(latitude_station_1(i))*sin(sidereal_time_1(i)), -cos(latitude_station_1(i));...
        -sin(sidereal_time_1(i)), cos(sidereal_time_1(i)), 0;...
        cos(latitude_station_1(i))*cos(sidereal_time_1(i)), ...
        cos(latitude_station_1(i))*sin(sidereal_time_1(i)), sin(latitude_station_1(i))];
    R_ECI_to_h_station_2 = [sin(latitude_station_2(i))*cos(sidereal_time_2(i)),...
        sin(latitude_station_2(i))*sin(sidereal_time_2(i)), -cos(latitude_station_2(i));...
        -sin(sidereal_time_2(i)), cos(sidereal_time_2(i)), 0;...
        cos(latitude_station_2(i))*cos(sidereal_time_2(i)), ...
        cos(latitude_station_2(i))*sin(sidereal_time_2(i)), sin(latitude_station_2(i))];
    R_ECI_to_h_station_3 = [sin(latitude_station_3(i))*cos(sidereal_time_3(i)),...
        sin(latitude_station_3(i))*sin(sidereal_time_3(i)), -cos(latitude_station_3(i));...
        -sin(sidereal_time_3(i)), cos(sidereal_time_3(i)), 0;...
        cos(latitude_station_3(i))*cos(sidereal_time_3(i)), ...
        cos(latitude_station_3(i))*sin(sidereal_time_3(i)), sin(latitude_station_3(i))];
    R_ECI_to_h_station_4 = [sin(latitude_station_4(i))*cos(sidereal_time_4(i)),...
        sin(latitude_station_4(i))*sin(sidereal_time_4(i)), -cos(latitude_station_4(i));...
        -sin(sidereal_time_4(i)), cos(sidereal_time_4(i)), 0;...
        cos(latitude_station_4(i))*cos(sidereal_time_4(i)), ...
        cos(latitude_station_4(i))*sin(sidereal_time_4(i)), sin(latitude_station_4(i))];

    r_S_ECI_1(i, 1:3) = R_EARTH*[cos(sidereal_time_1(i))*cos(latitude_station_1(i));...
        sin(sidereal_time_1(i))*cos(latitude_station_1(i)); sin(latitude_station_1(i))];
    r_S_ECI_2(i, 1:3) = R_EARTH*[cos(sidereal_time_2(i))*cos(latitude_station_2(i));...
        sin(sidereal_time_2(i))*cos(latitude_station_2(i)); sin(latitude_station_2(i))];
    r_S_ECI_3(i, 1:3) = R_EARTH*[cos(sidereal_time_3(i))*cos(latitude_station_3(i));...
        sin(sidereal_time_3(i))*cos(latitude_station_3(i)); sin(latitude_station_3(i))];
    r_S_ECI_4(i, 1:3) = R_EARTH*[cos(sidereal_time_4(i))*cos(latitude_station_4(i));...
        sin(sidereal_time_4(i))*cos(latitude_station_4(i)); sin(latitude_station_4(i))];

    r_S_TOPOGRAPHIC_1_CHECK(i, 1:3) = R_ECI_to_h_station_1*r_S_ECI_1(i, 1:3)';
    r_S_TOPOGRAPHIC_2_CHECK(i, 1:3) = R_ECI_to_h_station_2*r_S_ECI_2(i, 1:3)';
    r_S_TOPOGRAPHIC_3_CHECK(i, 1:3) = R_ECI_to_h_station_3*r_S_ECI_3(i, 1:3)';
    r_S_TOPOGRAPHIC_4_CHECK(i, 1:3) = R_ECI_to_h_station_4*r_S_ECI_4(i, 1:3)';

    v_s_ECI_1(i, 1:3) = w_EARTH*R_EARTH*[-sin(sidereal_time_1(i))*cos(latitude_station_1(i));...
        cos(sidereal_time_1(i))*cos(latitude_station_1(i)); 0];
    v_s_ECI_2(i, 1:3) = w_EARTH*R_EARTH*[-sin(sidereal_time_2(i))*cos(latitude_station_2(i));...
        cos(sidereal_time_2(i))*cos(latitude_station_2(i)); 0];
    v_s_ECI_3(i, 1:3) = w_EARTH*R_EARTH*[-sin(sidereal_time_3(i))*cos(latitude_station_3(i));...
        cos(sidereal_time_3(i))*cos(latitude_station_3(i)); 0];
    v_s_ECI_4(i, 1:3) = w_EARTH*R_EARTH*[-sin(sidereal_time_4(i))*cos(latitude_station_4(i));...
        cos(sidereal_time_4(i))*cos(latitude_station_4(i)); 0];
    
    % Obtain the radial distance from the position vector in the ECI frame
    % multiplied by the coordinate transformation matrix from the ECI frame
    % to the topocentric frame
    r_h_1(i, 1:3) = R_ECI_to_h_station_1*[X_ALL_WRT_EARTH_EME(i, 1); X_ALL_WRT_EARTH_EME(i, 2); X_ALL_WRT_EARTH_EME(i, 3)];
    r_h_2(i, 1:3) = R_ECI_to_h_station_2*[X_ALL_WRT_EARTH_EME(i, 1); X_ALL_WRT_EARTH_EME(i, 2); X_ALL_WRT_EARTH_EME(i, 3)];
    r_h_3(i, 1:3) = R_ECI_to_h_station_3*[X_ALL_WRT_EARTH_EME(i, 1); X_ALL_WRT_EARTH_EME(i, 2); X_ALL_WRT_EARTH_EME(i, 3)];
    r_h_4(i, 1:3) = R_ECI_to_h_station_4*[X_ALL_WRT_EARTH_EME(i, 1); X_ALL_WRT_EARTH_EME(i, 2); X_ALL_WRT_EARTH_EME(i, 3)];

    % Obtain the range values in the topocentric frame
    rho_1(i, 1:3) =  r_h_1(i, 1:3)' - r_s;
    rho_2(i, 1:3) =  r_h_2(i, 1:3)' - r_s;
    rho_3(i, 1:3) =  r_h_3(i, 1:3)' - r_s;
    rho_4(i, 1:3) =  r_h_4(i, 1:3)' - r_s;

    rho_measurements_1(i) = norm([(X_ALL_WRT_EARTH_EME(i, 1) - r_S_ECI_1(i, 1)); (X_ALL_WRT_EARTH_EME(i, 2) - r_S_ECI_1(i, 2));...
        (X_ALL_WRT_EARTH_EME(i, 3) - r_S_ECI_1(i, 3))]);
    rho_measurements_2(i) = norm([(X_ALL_WRT_EARTH_EME(i, 1) - r_S_ECI_2(i, 1)); (X_ALL_WRT_EARTH_EME(i, 2) - r_S_ECI_2(i, 2));...
        (X_ALL_WRT_EARTH_EME(i, 3) - r_S_ECI_2(i, 3))]);
    rho_measurements_3(i) = norm([(X_ALL_WRT_EARTH_EME(i, 1) - r_S_ECI_3(i, 1)); (X_ALL_WRT_EARTH_EME(i, 2) - r_S_ECI_3(i, 2));...
        (X_ALL_WRT_EARTH_EME(i, 3) - r_S_ECI_3(i, 3))]);
    rho_measurements_4(i) = norm([(X_ALL_WRT_EARTH_EME(i, 1) - r_S_ECI_4(i, 1)); (X_ALL_WRT_EARTH_EME(i, 2) - r_S_ECI_4(i, 2));...
        (X_ALL_WRT_EARTH_EME(i, 3) - r_S_ECI_4(i, 3))]);

    rho_dot_measurements_1(i) = 1/rho_measurements_1(i)*dot(transpose(X_ALL_WRT_EARTH_EME(i, 1:3)' - r_S_ECI_1(i, 1:3)'),...
        X_ALL_WRT_EARTH_EME(i, 4:6)'-v_s_ECI_1(i, 1:3)');
    rho_dot_measurements_2(i) = 1/rho_measurements_2(i)*dot(transpose(X_ALL_WRT_EARTH_EME(i, 1:3)' - r_S_ECI_2(i, 1:3)'),...
        X_ALL_WRT_EARTH_EME(i, 4:6)'-v_s_ECI_2(i, 1:3)');
    rho_dot_measurements_3(i) = 1/rho_measurements_3(i)*dot(transpose(X_ALL_WRT_EARTH_EME(i, 1:3)' - r_S_ECI_3(i, 1:3)'),...
        X_ALL_WRT_EARTH_EME(i, 4:6)'-v_s_ECI_3(i, 1:3)');
    rho_dot_measurements_4(i) = 1/rho_measurements_4(i)*dot(transpose(X_ALL_WRT_EARTH_EME(i, 1:3)' - r_S_ECI_4(i, 1:3)'),...
        X_ALL_WRT_EARTH_EME(i, 4:6)'-v_s_ECI_4(i, 1:3)');

    % Obtain the elevation angle of the spacecraft relative to each ground
    % station in the topocentric frame
    El_1(i) = asind(rho_1(i, 3)/norm(rho_1(i, 1:3)));
    El_2(i) = asind(rho_2(i, 3)/norm(rho_2(i, 1:3)));
    El_3(i) = asind(rho_3(i, 3)/norm(rho_3(i, 1:3)));
    El_4(i) = asind(rho_4(i, 3)/norm(rho_4(i, 1:3)));

    if(station_ID_data(i) == 1 && El_1(i) >= 5)
        station_1_observations = station_1_observations + 1;
        RHO_OBSERVATIONS_1(station_1_observations) = rho_measurements_1(i);
        RHO_DOT_OBSERVATIONS_1(station_1_observations) = rho_dot_measurements_1(i);
        OBSERVATION_TIME_1(station_1_observations) = t(i);
    elseif(station_ID_data(i) == 2 && El_2(i) >= 5)
        station_2_observations = station_2_observations + 1;
        RHO_OBSERVATIONS_2(station_2_observations) = rho_measurements_2(i);
        RHO_DOT_OBSERVATIONS_2(station_2_observations) = rho_dot_measurements_2(i);
        OBSERVATION_TIME_2(station_2_observations) = t(i);
    elseif(station_ID_data(i) == 3 && El_3(i) >= 5)
        station_3_observations = station_3_observations + 1;
        RHO_OBSERVATIONS_3(station_3_observations) = rho_measurements_3(i);
        RHO_DOT_OBSERVATIONS_3(station_3_observations) = rho_dot_measurements_3(i);
        OBSERVATION_TIME_3(station_3_observations) = t(i);
     elseif(station_ID_data(i) == 4 && El_4(i) >= 5)
        station_4_observations = station_4_observations + 1;
        RHO_OBSERVATIONS_4(station_4_observations) = rho_measurements_4(i);
        RHO_DOT_OBSERVATIONS_4(station_4_observations) = rho_dot_measurements_4(i);
        OBSERVATION_TIME_4(station_4_observations) = t(i);
    end
end

% Check to see if any of the measurements overlap
[~, ~, index_time_2] = intersect(OBSERVATION_TIME_1, OBSERVATION_TIME_2);
for i = index_time_2
    OBSERVATION_TIME_2(i) = [];
    RHO_OBSERVATIONS_2(i) = [];
    RHO_DOT_OBSERVATIONS_2(i) = [];
end
clear index_time_2

[~, ~, index_time_3] = intersect(OBSERVATION_TIME_1, OBSERVATION_TIME_3);
for i = index_time_3
    OBSERVATION_TIME_3(i) = [];
    RHO_OBSERVATIONS_3(i) = [];
    RHO_DOT_OBSERVATIONS_3(i) = [];
end
clear index_time_3

[~, ~, index_time_4] = intersect(OBSERVATION_TIME_1, OBSERVATION_TIME_4);
for i = index_time_4
    OBSERVATION_TIME_4(i) = [];
    RHO_OBSERVATIONS_4(i) = [];
    RHO_DOT_OBSERVATIONS_4(i) = [];
end
clear index_time_4

[~, ~, index_time_3] = intersect(OBSERVATION_TIME_2, OBSERVATION_TIME_3);
for i = index_time_3
    OBSERVATION_TIME_3(i) = [];
    RHO_OBSERVATIONS_3(i) = [];
    RHO_DOT_OBSERVATIONS_3(i) = [];
end
clear index_time_3

[~, ~, index_time_4] = intersect(OBSERVATION_TIME_2, OBSERVATION_TIME_4);
for i = index_time_4
    OBSERVATION_TIME_4(i) = [];
    RHO_OBSERVATIONS_4(i) = [];
    RHO_DOT_OBSERVATIONS_4(i) = [];
end
clear index_time_4

[~, ~, index_time_4] = intersect(OBSERVATION_TIME_3, OBSERVATION_TIME_4);
for i = index_time_4
    OBSERVATION_TIME_4(i) = [];
    RHO_OBSERVATIONS_4(i) = [];
    RHO_DOT_OBSERVATIONS_4(i) = [];
end
clear index_time_4

% Let's start the process of storing these value into one file with each
% measurement corresponding to its station ID, time epoch, and range and
% range rate values
TIME_OBS_VEC_COMBINED = [OBSERVATION_TIME_1, OBSERVATION_TIME_2, OBSERVATION_TIME_3, OBSERVATION_TIME_4];
STATION_ID_COMBINED = [ones(size(OBSERVATION_TIME_1)), 2*ones(size(OBSERVATION_TIME_2)),...
    3*ones(size(OBSERVATION_TIME_3)), 4*ones(size(OBSERVATION_TIME_4))];
RHO_OBS_COMBINED = [RHO_OBSERVATIONS_1, RHO_OBSERVATIONS_2, RHO_OBSERVATIONS_3, RHO_OBSERVATIONS_4];
RHO_DOT_OBS_COMBINED = [RHO_DOT_OBSERVATIONS_1, RHO_DOT_OBSERVATIONS_2, RHO_DOT_OBSERVATIONS_3, RHO_DOT_OBSERVATIONS_4];

% Arrange the observations using the sorted time values
[TIME_OBS, j] = sort(TIME_OBS_VEC_COMBINED);
STATION_ID = STATION_ID_COMBINED(j);
RHO_OBS = RHO_OBS_COMBINED(j);
RHO_DOT_OBS = RHO_DOT_OBS_COMBINED(j);

for i = 1:length(TIME_OBS)
    % Adding noise to the system
    if(STATION_ID(i) == 4)
        sigma_rho(i) = 10E-3;
        sigma_rho_dot(i) = 1E-6;
    else
        sigma_rho(i) = 1E-3;
        sigma_rho_dot(i) = 0.1E-6;
    end

    rho_rand(i) = sigma_rho(i)*randn(1, 1);
    rho_dot_rand(i) = sigma_rho_dot(i)*randn(1, 1);
end

 % True measurements
RHO_MEASUREMENTS = RHO_OBS + rho_rand;
RHO_DOT_MEASUREMENTS = RHO_DOT_OBS + rho_dot_rand;

j = 1;
for i = 1:length(TIME_OBS)
    if(TIME_OBS(i) < 6*86400)
        TIME_OBS_1(i) = TIME_OBS(i);
        STATION_ID_1(i) = STATION_ID(i);
        RHO_DOT_OBS_1(i) = RHO_DOT_MEASUREMENTS(i) + range_rate_bias;
    elseif(TIME_OBS(i) >= 6*86400)
        TIME_OBS_2(j) = TIME_OBS(i);
        STATION_ID_2(j) = STATION_ID(i);
        RHO_OBS_2(j) = RHO_MEASUREMENTS(i);
        RHO_DOT_OBS_2(j) = RHO_DOT_MEASUREMENTS(i);
        j = j+1;
    end
end

figure(1);
plot(OBSERVATION_TIME_1/86400, RHO_DOT_OBSERVATIONS_1, 'ro');
title("Range Rate Observations vs. Time");
xlabel("time (days)");
ylabel("Range Rate (km/s)");
grid on;
hold on;
plot(OBSERVATION_TIME_2/86400, RHO_DOT_OBSERVATIONS_2, 'bo');
hold on;
plot(OBSERVATION_TIME_3/86400, RHO_DOT_OBSERVATIONS_3, 'go');
hold on;
plot(OBSERVATION_TIME_4/86400, RHO_DOT_OBSERVATIONS_4, 'ko');
legend("Station 1", "Station 2", "Station 3", "Station 4");
legend("Location", "northeastoutside");
legend('Orientation','vertical');

figure(2);
plot(OBSERVATION_TIME_1/86400, RHO_OBSERVATIONS_1, 'ro');
title("Range Observations vs. Time");
xlabel("time (days)");
ylabel("Range (km)");
grid on;
hold on;
plot(OBSERVATION_TIME_2/86400, RHO_OBSERVATIONS_2, 'bo');
hold on;
plot(OBSERVATION_TIME_3/86400, RHO_OBSERVATIONS_3, 'go');
hold on;
plot(OBSERVATION_TIME_4/86400, RHO_OBSERVATIONS_4, 'ko');
legend("Station 1", "Station 2", "Station 3");
legend("Location", "northeastoutside");
legend('Orientation','vertical');

figure(3);
plot(t/86400, El_1, 'r');
title("Elevation Angle vs. Time");
xlabel("time (days)");
ylabel("Elevation Angle (deg)");
grid on;
hold on;
plot(t/86400, El_2, 'b');
hold on;
plot(t/86400, El_3, 'g');
hold on;
plot(t/86400, El_4, 'k');
legend("Station 1", "Station 2", "Station 3", "Station 4");
legend("Location", "northeastoutside");
legend('Orientation','vertical');

orig_raw_data;
t1 = data1(:, 1);
station_1 = data1(:, 2);
range_rate_1 = data1(:, 3);
range_1 = zeros(size(data1(:, 3)));

t2 = data2(:, 1);
station_2 = data2(:, 2);
range_2 = data2(:, 3);
range_rate_2 = data2(:, 4);

t_all = [t1; t2];
station_all = [station_1; station_2];
range_all = [range_1; range_2];
range_rate_all = [range_rate_1; range_rate_2];

% Arrange into a table and export to a text file
t_object_1 = table(TIME_OBS_1', STATION_ID_1', RHO_DOT_OBS_1', 'VariableNames', {'Time (s)','Station ID', 'Range Rate (km/s)'});
writetable(t_object_1, './data test/observations_1.csv', 'WriteMode', 'overwrite');
t_object_2 = table(TIME_OBS_2', STATION_ID_2', RHO_OBS_2', RHO_DOT_OBS_2', 'VariableNames', {'Time (s)','Station ID', 'Range (km)', 'Range Rate (km/s)'});
writetable(t_object_2, './data test/observations_2.csv', 'WriteMode', 'overwrite');

function dXdt = EoM(t, X, ET0, mu_SUN, mu_EARTH, pSRP, A_SC, rho_r, m)
    % Earth emphemeris and taking the sun's motion relative to Earth to get r31
    xEarth_ephemeris = cspice_spkezr('Earth',ET0+t, 'ECLIPJ2000', 'NONE','Sun');
    r_13_vec = xEarth_ephemeris(1:3);
    r_31_vec = -r_13_vec;
    r_31_norm = norm(r_31_vec);

    r_12_vec = X(1:3);
    r_12_norm = norm(r_12_vec);

    r_32_vec =  r_12_vec - r_13_vec;
    r_32_norm = norm(r_32_vec);
    kSRP = 0.91;

    dXdt(1:3) = X(4:6);
    dXdt(4:6) = -mu_SUN*r_12_vec/r_12_norm^3 - mu_EARTH*(r_32_vec/r_32_norm^3 - r_31_vec/r_31_norm^3) + kSRP*pSRP*A_SC*(1+rho_r)/m*r_12_vec/r_12_norm;
    dXdt = dXdt';
end