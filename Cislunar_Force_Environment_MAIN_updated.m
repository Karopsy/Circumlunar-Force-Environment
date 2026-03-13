%--------------------------------------------------------------------------
%
% Objective of this code is to compute a graph that details the evolution
% of different forces with respect to the distance from the surface of the
% moon.
%                
%
% Inputs:
%   r_MI               Satellite position vector in the inertial frame
%   rot_mat             Transformation matrix from Inertial to body-fixed system (MI2PA for the moon)
%   C(n,m), S(n,m)      Spherical gravity harmonics coefficients (normalized)
%   N(n,m)              Normalization factors
%   M(n,m), W(n,m)      Normalized SGH Functions
%   degree              Maximum degree
%   order               Maximum order (m_max<=n_max; m_max=0 for zonals, only)
%
% Output:
%   
%
%
% Last modified:   15/Apr/2024 - Louis Carton
%                  10/Mar/2026 - Louis Carton
% 
%--------------------------------------------------------------------------

clear all 
clc
%Load SPICE depending on which laptop
%--------- Windows -----------
% %userdir = getenv("C:/Program Files/");
% % Load SPICE kernel files into Matlab
% kernels = {'spice_data/naif0012.tls','spice_data/de421.bsp','spice_data/gm_de431.tpc','spice_data/pck00010.tpc'};
% %,'spice_data/moon_080317.tf'};
% %'spice_data/moon_pa_de431_1900-2050.bpc'
% cspice_furnsh(kernels);
%----------- Mac ------------------
userdir ='/Users/louis/Documents/MATLAB/';
%  Add specified folder to the top of the search path
addpath([ userdir , '/mice_mac/lib' ])
addpath([ userdir , '/mice_mac/src/mice' ])
% Construct a meta kernel, “standard.tm”, which will be used to load the needed
% generic kernels: “naif0011.tls”, “de421.bsp”, and “pck00010.tpc”.
% Load the generic kernels using the meta kernel, and a Cassini spk.
    cspice_furnsh([ userdir , '/spice_data/de441.bsp' ]);                       % Planetary ephemerides
    cspice_furnsh([ userdir , '/spice_data/pck00010.tpc' ]);                    % Planet orientation and radii
    cspice_furnsh([ userdir , '/spice_data/naif0011.tls' ]);
    cspice_furnsh([ userdir , '/spice_data/gm_de431.tpc' ]);
    cspice_furnsh([ userdir , '/spice_data/moon_080317.tf' ]);
    cspice_furnsh([ userdir , '/spice_data/moon_pa_de421_1900-2050.bpc' ]);
    cspice_furnsh([ userdir , '/spice_data/mar097.bsp' ]);
    cspice_furnsh([ userdir , '/spice_data/sat393.bsp' ]);
    cspice_furnsh([ userdir , '/spice_data/ura178.bsp' ]);
    cspice_furnsh([ userdir , '/spice_data/jup341.bsp' ]);
    cspice_furnsh([ userdir , '/spice_data/nep087.bsp' ]);
%---------------------------------------------------------

load mu_moon.mat; load S_grgm600a.mat; load C_grgm600a.mat; load Normalization_factors.mat, 
load radius_moon.mat

mu_moon_km3 = mu_moon * 1e-9;
radius_moon_km = radius_moon * 1e-3;
 
%%

% Get the whole family of equatorial, circular orbits with r varying from surface to Hill's sphere 

%---------------------------------------VARIABLES DEFINITON--------------------------------------------
%DISTANCE DEFINITION:
d = linspace(radius_moon*1e-3,100000,5e3); %km
r_BF_equatorial = zeros(3,length(d));
r_BF_45_lat_45_lon = zeros(3,length(d));


for i=1:length(d)
    r_BF_equatorial(1:3,i) = [d(i) 0 0]'; %km
    r_BF_45_lat_45_lon(1:3,i) = [d(i)/2 d(i)/2 d(i)/sqrt(2)]'; %km
   
end

%TIME DEFINITION
%At a certain time: get the positon/velocity of 3rd bodies (at perilune and
%apolune dates:
%https://www.moonsighting.com/perigee-apogee-new-full.html#:~:text=New%20Moon%20Full%20Moon%202025,if%20closer%20to%20new%20Moon.
real_start_time_perilune = juliandate(datetime('2026-12-24 20:27','InputFormat','yyyy-MM-dd HH:mm'));
real_start_time_apolune = juliandate(datetime('2026-12-11 6:47','InputFormat','yyyy-MM-dd HH:mm'));

time_UTC_perilune = datetime(real_start_time_perilune,'convertfrom','juliandate');
time_UTC_apolune = datetime(real_start_time_apolune,'convertfrom','juliandate');

if isa(time_UTC_perilune,'datetime') == 1
    time_UTC_perilune = char(time_UTC_perilune);
    time_UTC_apolune = char(time_UTC_apolune);
end
time_ET_perilune = cspice_str2et(time_UTC_perilune);
time_ET_apolune = cspice_str2et(time_UTC_apolune);

%Compute the rotation matrices for each time: (not using the
%ephemeris-precision frames s.t MOON_ME and MOON_PA)
rot_ICRF2BF_perilune = cspice_pxform('J2000', 'IAU_MOON', time_ET_perilune); 
rot_ICRF2BF_apolune = cspice_pxform('J2000', 'IAU_MOON', time_ET_apolune); 
%-----------------------------------------------------------------------------------------------------------------

%Note the variation of the apohelion and perihelion for Sun gravity AND
%solid tide is not studied because the difference in distance is less than
%4% compared to the perigee and apogee that has a difference of about 13% 

%-----------------------------------VARIABLES SELECTION-----------------------------------------------
%Choose the desired type of position (equatorial, 45-45, etc -> to be
%changed at the beginning of this code + converted in meters:

plot_type = input("Enter the configuration desired ('Cislunar' or 'Translunar'):"); % 'cislunar' or 'translunar'
spacecraft_position = input("Enter the configuration of the spacecraft in space ('Equatorial' or '45_lat_45_lon'):"); % 'equatorial' or 'inclined' 

if strcmpi(plot_type, 'cislunar') == 1
    sign = 1 ;

else 
    sign = -1;
end

if strcmpi(spacecraft_position,'equatorial') ==1 
    r_BF_type_km = r_BF_equatorial;
else
    r_BF_type_km = r_BF_45_lat_45_lon;
    spacecraft_position = '$45^{\circ}$ lat $45^{\circ}$ lon';

end

time_ET = time_ET_perilune;
rot_ICRF2BF = rot_ICRF2BF_perilune;
%-----------------------------------------------------------------------------------------------------------------


%---------------------------
%For zonal harmonics 
%---------------------------

%Norm:
a_SGH_J2_norm = zeros(1,length(d));%Zonal Harmonic
a_SGH_C21_norm = zeros(1,length(d));%Tesseral Harmonic
a_SGH_C22_norm = zeros(1,length(d));%Sectorial Harmonic
a_SGH_S21_norm = zeros(1,length(d));%Tesseral Harmonic
a_SGH_S22_norm = zeros(1,length(d));%Sectorial Harmonic

a_SGH_J3_norm = zeros(1,length(d));%Zonal Harmonic
a_SGH_C31_norm = zeros(1,length(d));%Tesseral Harmonic
a_SGH_C32_norm = zeros(1,length(d));%Tesseral Harmonic
a_SGH_C33_norm = zeros(1,length(d));%Sectorial Harmonic
a_SGH_S31_norm = zeros(1,length(d));%Tesseral Harmonic 
a_SGH_S32_norm = zeros(1,length(d));%Tesseral Harmonic
a_SGH_S33_norm = zeros(1,length(d));%Sectorial Harmonic

a_SGH_J4_norm = zeros(1,length(d));%Zonal Harmonics
a_SGH_J5_norm = zeros(1,length(d));%Zonal Harmonics
a_SGH_J6_norm = zeros(1,length(d));%Zonal Harmonics

%Full components:
a_SGH_J2 = zeros(3,length(d));%Zonal Harmonic
a_SGH_C21 = zeros(3,length(d));%Tesseral Harmonic
a_SGH_C22 = zeros(3,length(d));%Sectorial Harmonic
a_SGH_S21 = zeros(3,length(d));%Tesseral Harmonic
a_SGH_S22 = zeros(3,length(d));%Sectorial Harmonic

a_SGH_J3 = zeros(3,length(d));%Zonal Harmonic
a_SGH_C31 = zeros(3,length(d));%Tesseral Harmonic
a_SGH_C32 = zeros(3,length(d));%Tesseral Harmonic
a_SGH_C33 = zeros(3,length(d));%Sectorial Harmonic
a_SGH_S31 = zeros(3,length(d));%Tesseral Harmonic 
a_SGH_S32 = zeros(3,length(d));%Tesseral Harmonic
a_SGH_S33 = zeros(3,length(d));%Sectorial Harmonic

a_SGH_J4 = zeros(3,length(d));%Zonal Harmonics
a_SGH_J5 = zeros(3,length(d));%Zonal Harmonics
a_SGH_J6 = zeros(3,length(d));%Zonal Harmonics

%----------------------------------------------------------


J2 = -C(3,1); J4 = C(5,1); J6 = C(7,1);
J3 = -C(4,1); J5 = -C(6,1);

A = zeros(3,1); A(3,1) = J2;
A1 = zeros(3,2); A1(3,2) = C(3,2);
A2 = zeros(3,3); A2(3,3) = C(3,3);
Aa = zeros(3,2); Aa(3,2) = S(3,2);
Ab = zeros(3,3); Ab(3,3) = S(3,3);

F  = zeros(4,1); F(4,1) = J3;
F1 = zeros(4,2); F1(4,2) = C(4,2);
F2 = zeros(4,3); F2(4,3) = C(4,3);
F3 = zeros(4,4); F3(4,4) = C(4,4);
Fa = zeros(4,2); Fa(4,2) = S(4,2);
Fb = zeros(4,3); Fb(4,3) = S(4,3);
Fc = zeros(4,4); Fc(4,4) = -S(4,4);


D = zeros(5,1);
D(5,1) = J4;

G = zeros(6,1);
G(6,1) = J5;

E = zeros(7,1);
E(7,1) = J6;


%---------------------------
%For 3rd body perturbation
%---------------------------
%Norm:
a_PM_Earth_perilune_norm = zeros(1,length(d));
a_PM_Earth_apolune_norm = zeros(1,length(d));
a_PM_Sun_norm = zeros(1,length(d));
a_PM_Mercury_norm = zeros(1,length(d));
a_PM_Venus_norm = zeros(1,length(d));
a_PM_Mars_norm = zeros(1,length(d));
a_PM_Jupiter_norm = zeros(1,length(d));
a_PM_Saturn_norm = zeros(1,length(d));
a_PM_Uranus_norm = zeros(1,length(d));
a_PM_Neptune_norm = zeros(1,length(d));

%Full components:

a_PM_Earth_perilune = zeros(3,length(d)); %Earth_Max
a_PM_Earth_apolune = zeros(3,length(d)); %Earth_Min
a_PM_Sun = zeros(3,length(d));
a_PM_Mercury = zeros(3,length(d));
a_PM_Venus = zeros(3,length(d));
a_PM_Mars = zeros(3,length(d));
a_PM_Jupiter = zeros(3,length(d));
a_PM_Saturn = zeros(3,length(d));
a_PM_Uranus = zeros(3,length(d));
a_PM_Neptune = zeros(3,length(d));


%Sun
X_sun = cspice_spkezr('Sun',time_ET,'J2000','NONE','301');
%a_sun =  149.6e9; %m - semimajor axis to earth
%r_sun_MoonFixed = [a_sun 0 0]';
r_sun_ICRF = X_sun(1:3);
r_sun_BF = rot_ICRF2BF * r_sun_ICRF;
a_sun = norm(r_sun_ICRF);
mu_sun = cspice_bodvrd( 'SUN', 'GM', 1 );
%Earth
%a_earth = 384400e3; %m - semimajor axis to moon
%r_earth_MoonFixed = [a_earth 0 0]';

%Moon at perilune distance == shortest distance -> Earth Max on graph
X_earth_perilune = cspice_spkezr('399',time_ET_perilune,'J2000','NONE','301');
r_earth_ICRF_perilune = X_earth_perilune(1:3);
r_earth_BF_perilune = rot_ICRF2BF_perilune * r_earth_ICRF_perilune;
a_earth_perilune = norm(r_earth_ICRF_perilune);

%Moon at apolune distance == longest distance -> Earth Min on graph
X_earth_apolune = cspice_spkezr('399',time_ET_apolune,'J2000','NONE','301');
r_earth_ICRF_apolune = X_earth_apolune(1:3);
r_earth_BF_apolune = rot_ICRF2BF_apolune * r_earth_ICRF_apolune;
a_earth_apolune = norm(r_earth_ICRF_apolune);

mu_earth = cspice_bodvrd( 'EARTH', 'GM', 1 );

%Mercury
X_mercury = cspice_spkezr('199',time_ET,'J2000','NONE','301');
%a_mercury = abs(a_sun - 57.9e9); %m - sma to earth
r_mercury_ICRF = X_mercury(1:3);
a_mercury = norm(r_mercury_ICRF);
mu_mercury = cspice_bodvrd( 'MERCURY', 'GM', 1 );
%Venus
X_venus = cspice_spkezr('299',time_ET,'J2000','NONE','301');
%a_venus = abs(a_sun - 108.2e9); %m - sma to earth
r_venus_ICRF = X_venus(1:3);
a_venus = norm(r_venus_ICRF);
mu_venus = cspice_bodvrd( 'VENUS', 'GM', 1 );
%Mars
X_mars = cspice_spkezr('499',time_ET,'J2000','NONE','301');
%a_mars = abs(a_sun - 228.0e9); %m - sma to earth
r_mars_ICRF = X_mars(1:3);
a_mars = norm(r_mars_ICRF);
mu_mars = cspice_bodvrd( 'MARS', 'GM', 1 );
% %Jupiter
X_jupiter = cspice_spkezr('599',time_ET,'J2000','NONE','301');
%a_jupiter = abs(a_sun - 778.5e9); %m - sma to earth
r_jupiter_ICRF = X_jupiter(1:3);
a_jupiter = norm(r_jupiter_ICRF);
mu_jupiter = cspice_bodvrd( 'JUPITER', 'GM', 1 );
%Saturn
X_saturn = cspice_spkezr('699',time_ET,'J2000','NONE','301');
%a_saturn = abs(a_sun - 1432.0e9); %m - sma to earth
r_saturn_ICRF = X_saturn(1:3);
a_saturn = norm(r_saturn_ICRF);
mu_saturn = cspice_bodvrd( 'SATURN', 'GM', 1 );
%Uranus
X_uranus = cspice_spkezr('799',time_ET,'J2000','NONE','301');
%a_uranus = abs(a_sun - 2867.0e9); %m - sma to earth
r_uranus_ICRF = X_uranus(1:3);
a_uranus = norm(r_uranus_ICRF);
mu_uranus = cspice_bodvrd( 'URANUS', 'GM', 1 );
%Neptune
X_neptune = cspice_spkezr('899',time_ET,'J2000','NONE','301');
%a_neptune = abs(a_sun - 4515.0e9); %m - sma to earth
r_neptune_ICRF = X_neptune(1:3);
a_neptune = norm(r_neptune_ICRF);
mu_neptune = cspice_bodvrd( 'NEPTUNE', 'GM', 1 );


%---------------------------
%For solid tides
%---------------------------

a_Solid_Tides_perilune = zeros(3,length(d));
a_Solid_Tides_apolune = zeros(3,length(d));

a_Solid_Tides_perilune_norm = zeros(1,length(d));
a_Solid_Tides_apolune_norm = zeros(1,length(d));

%----------------------------
%For Solar Radiation Pressure & Albedo
%----------------------------
Cr = 1.8; %see "Satellite Orbits" p78 for more info 
Area = 1; %m^2 from the official NASA Layout
Mass = 1018; %kg Wet mass

a_SRP = zeros(3,length(d));
a_SRP_norm = zeros(1,length(d));

%---------------
%For Relativity
%---------------
a_REL = zeros(3,length(d));
a_REL_norm = zeros(1,length(d));

%% Get the Accelerations by components
%-------------------- Iventory Accelerations -----------------------------%


%1) 2-body gravity: 
a_2BP = -mu_moon_km3./(d).^2;

%2) GSH Components:

%Check which version of the function of SGH_Component

%-- Original Version of SGH_Component --
% for i=1:length(d)
%     a_SGH_radial_J2(i) = SGH_Component(A,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_C21(i) = SGH_Component(A1,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_C22(i) = SGH_Component(A2,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_S21(i) = SGH_Component(Aa,radius_moon,mu_moon,d(i)*1e3,'S');
%     a_SGH_radial_S22(i) = SGH_Component(Ab,radius_moon,mu_moon,d(i)*1e3,'S');
% 
%     a_SGH_radial_J3(i) = SGH_Component(F,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_C31(i) = SGH_Component(F1,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_C32(i) = SGH_Component(F2,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_C33(i) = SGH_Component(F3,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_S31(i) = SGH_Component(Fa,radius_moon,mu_moon,d(i)*1e3,'S');
%     a_SGH_radial_S32(i) = SGH_Component(Fb,radius_moon,mu_moon,d(i)*1e3,'S');
%     a_SGH_radial_S33(i) = SGH_Component(Fc,radius_moon,mu_moon,d(i)*1e3,'S');
% 
% 
%     a_SGH_radial_J4(i) = SGH_Component(D,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_J5(i) = SGH_Component(G,radius_moon,mu_moon,d(i)*1e3,'C');
%     a_SGH_radial_J6(i) = SGH_Component(E,radius_moon,mu_moon,d(i)*1e3,'C');
% end

%-- Verified Version of GSH computation (verified a second time using gottlieb formulation on the 25th of Feb 2026) --
for i=1:length(d)

    %Acc full component - converted in ICRF frame: (using the rot matrix at
    %the selected time).
    a_SGH_J2(:,i) = rot_ICRF2BF * SGH_Component(A,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_C21(:,i) = rot_ICRF2BF * SGH_Component(A1,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_C22(:,i) = rot_ICRF2BF * SGH_Component(A2,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_S21(:,i) = rot_ICRF2BF * SGH_Component(Aa,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'S',N);
    a_SGH_S22(:,i) = rot_ICRF2BF * SGH_Component(Ab,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'S',N);

    a_SGH_J3(:,i) = rot_ICRF2BF * SGH_Component(F,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_C31(:,i) = rot_ICRF2BF * SGH_Component(F1,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_C32(:,i) = rot_ICRF2BF * SGH_Component(F2,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_C33(:,i) = rot_ICRF2BF * SGH_Component(F3,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_S31(:,i) = rot_ICRF2BF * SGH_Component(Fa,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'S',N);
    a_SGH_S32(:,i) = rot_ICRF2BF * SGH_Component(Fb,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'S',N);
    a_SGH_S33(:,i) = rot_ICRF2BF * SGH_Component(Fc,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'S',N);


    a_SGH_J4(:,i) = rot_ICRF2BF * SGH_Component(D,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_J5(:,i) = rot_ICRF2BF * SGH_Component(G,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);
    a_SGH_J6(:,i) = rot_ICRF2BF * SGH_Component(E,radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),'C',N);

    %Acc norm:
    a_SGH_J2_norm(i) = norm(a_SGH_J2(:,i));
    a_SGH_C21_norm(i) = norm(a_SGH_C21(:,i));
    a_SGH_C22_norm(i) = norm(a_SGH_C22(:,i));
    a_SGH_S21_norm(i) = norm(a_SGH_S21(:,i));
    a_SGH_S22_norm(i) = norm(a_SGH_S22(:,i));
    
    a_SGH_J3_norm(i) = norm(a_SGH_J3(:,i));
    a_SGH_C31_norm(i) = norm(a_SGH_C31(:,i));
    a_SGH_C32_norm(i) = norm(a_SGH_C32(:,i));
    a_SGH_C33_norm(i) = norm(a_SGH_C33(:,i));
    a_SGH_S31_norm(i) = norm(a_SGH_S31(:,i));
    a_SGH_S32_norm(i) = norm(a_SGH_S32(:,i));
    a_SGH_S33_norm(i) = norm(a_SGH_S33(:,i));

    a_SGH_J4_norm(i) = norm(a_SGH_J4(:,i));
    a_SGH_J5_norm(i) = norm(a_SGH_J5(:,i));
    a_SGH_J6_norm(i) = norm(a_SGH_J6(:,i));

end


%3Alpha) Solid Earth+Sun Tides:
% 
% for i=1:length(d)
%     a_Solid_Tides(:,i) = Solid_Tides_Component(radius_moon*1e3,mu_moon,d(i)*1e3,a_earth,mu_earth*1e9,a_sun,mu_sun*1e9);
% end

%3) Earth+Sun Solid Tides - converted in ICRF frame:
for i=1:length(d)
    a_Solid_Tides_perilune(:,i) = rot_ICRF2BF_perilune * Solid_Tides_Component(radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),r_earth_BF_perilune,mu_earth,r_sun_BF,mu_sun,N);
    a_Solid_Tides_apolune(:,i) = rot_ICRF2BF_apolune * Solid_Tides_Component(radius_moon_km,mu_moon_km3,r_BF_type_km(:,i),r_earth_BF_apolune,mu_earth,r_sun_BF,mu_sun,N);
    
    a_Solid_Tides_perilune_norm(i) = norm(a_Solid_Tides_perilune(:,i));
    a_Solid_Tides_apolune_norm(i) = norm(a_Solid_Tides_apolune(:,i));
end


%4) Third body - along the x-axis in the ICRF frame (cheated because
%otherwise it is not the real acc

for i=1:length(d)
%     %--------------------------------------
%     %To put the satellite pos vector into the correct frame
%     r_ICRF_type_km = rot_ICRF2BF * r_BF_type_km(:,i);
% 
%     r_ICRF_perilune_km = rot_ICRF2BF_perilune * r_BF_type_km(:,i);
%     r_ICRF_apolune_km = rot_ICRF2BF_apolune * r_BF_type_km(:,i);
%     %--------------------------------------
    
    %--------------------------------------
    %Full Components:
    a_PM_Earth_perilune(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_earth_perilune;0;0],mu_earth); %Earth Max
    a_PM_Earth_apolune(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_earth_apolune;0;0],mu_earth);% Earth Min

    a_PM_Sun(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_sun;0;0],mu_sun);
    a_PM_Mercury(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_mercury;0;0],mu_mercury);
    a_PM_Venus(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_venus;0;0],mu_venus);
    a_PM_Mars(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_mars;0;0],mu_mars);
    a_PM_Jupiter(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_jupiter;0;0],mu_jupiter);
    a_PM_Saturn(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_saturn;0;0],mu_saturn);
    a_PM_Uranus(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_uranus;0;0],mu_uranus);
    a_PM_Neptune(:,i) = AccelPointMass(r_BF_type_km(:,i),sign.*[a_neptune;0;0],mu_neptune);

    %Norms:
    a_PM_Earth_perilune_norm(i) = norm(a_PM_Earth_perilune(:,i));
    a_PM_Earth_apolune_norm(i) = norm(a_PM_Earth_apolune(:,i));
    a_PM_Sun_norm(i) = norm(a_PM_Sun(:,i));
    a_PM_Mercury_norm(i) = norm(a_PM_Mercury(:,i));
    a_PM_Venus_norm(i) = norm(a_PM_Venus(:,i));
    a_PM_Mars_norm(i) = norm(a_PM_Mars(:,i));
    a_PM_Jupiter_norm(i) = norm(a_PM_Jupiter(:,i));
    a_PM_Saturn_norm(i) = norm(a_PM_Saturn(:,i));
    a_PM_Uranus_norm(i) = norm(a_PM_Uranus(:,i));
    a_PM_Neptune_norm(i) = norm(a_PM_Neptune(:,i));
    %--------------------------------------
end


a_PM_Planets_norm = a_PM_Mercury_norm + a_PM_Venus_norm + a_PM_Mars_norm + a_PM_Jupiter_norm + a_PM_Saturn_norm + a_PM_Uranus_norm + a_PM_Neptune_norm;

%4) Solar Radiation Pressure & Albedo -> NEEDS the inputs in meters !!
for i=1:length(d)
    %--------------------------------------
    %To put the satellite pos vector into the correct frame
    r_ICRF_type_km = rot_ICRF2BF * r_BF_type_km(:,i);
    %--------------------------------------

    a_SRP(:,i) = AccelSRP(r_ICRF_type_km*1e3,r_earth_ICRF_apolune*1e3,r_sun_ICRF*1e3,Area,Mass,Cr,'none') * 1e-3; %the r_earth_ICRF_apolune is useless because we do not use a shadow model: consider that the S/C is always seeing the Sun
    a_SRP_norm(i) = norm( a_SRP(:,i));
    %a_Albedo(i) = AccelAlbedo(d(i)*1e3,a_earth,a_sun,Area,Mass,Cr);
end

%5) Relativity -> NEEDS the inputs in meters !!
for i=1:length(d)
    %--------------------------------------
    %To put the satellite pos vector into the correct frame
    r_ICRF_type_km = rot_ICRF2BF * r_BF_type_km(:,i);
    %--------------------------------------
    v = sqrt(mu_moon/(d(i)*1e3)); %in m/s -> assuming a circular trajectory
    v_vec = [0 v 0]'; %inertial frame (not right for the 45 lat 45 lon but whatever

    a_REL(:,i) = AccelRelativity(r_ICRF_type_km*1e3,v_vec,mu_moon) * 1e-3; %to convert into km/s^2

    a_REL_norm(i) = norm(a_REL(:,i));

end


%% Plot using absolute position (km) + position ratio (r/rMoon)
% close(figure(1));
% figure(1);
% x1 = (d / radius_moon_km);
% 
% % Define the desired points for alignment
% x1_points = [ 1.586, 36.93];
% x2_points = [ 2756, 64200];
% 
% % Perform linear interpolation to find x2 values
% x2 = interp1(x1_points, x2_points, x1, 'spline', 'extrap');
% 
% % Figure details
% t = tiledlayout(1, 1);
% 
% % ----- Second Plot ------------
% ax2 = axes(t);
% ax2.Color = 'b';
% ax2.XAxis.Scale = 'log';
% ax2.XAxisLocation = 'top';
% ax2.YAxis.Visible = 'off';
% xlabel(ax2, 'Position - [km]', 'Interpreter', 'latex')
% xtickangle(ax2, 45)
% 
% % ------ First Plot----------
% ax1 = axes(t);
% % linking axis
% linkprop([ax1, ax2], {'Units', 'Position', 'ActivePositionProperty'});
% 
% % Start inserting the data
% loglog(x1,abs(a_2BP),'red','LineWidth',1.5), hold on
% 
% loglog(x1,abs(a_SGH_J2_norm),'Color',"#FF00FF",'LineWidth',1.5), hold on
% loglog(x1,abs(a_SGH_C21_norm),'-.','Color',"#FF00FF",'LineWidth',0.5), hold on
% %was deleted
% %loglog(x1,abs(a_SGH_C22),':','Color',"#FF00FF",'LineWidth',1), hold on %// super low   
% loglog(x1,abs(a_SGH_S21_norm),':','Color',"#FF00FF",'LineWidth',2), hold on
% loglog(x1,abs(a_SGH_S22_norm),'--','Color',"#FF00FF",'LineWidth',0.5), hold on
% 
% loglog(x1,abs(a_SGH_J3_norm),'Color',"k",'LineWidth',1.5), hold on
% loglog(x1,abs(a_SGH_C31_norm),'-.','Color',"k",'LineWidth',0.5), hold on
% %was deleted
% %loglog(x1,abs(a_SGH_C32),':','Color',"k",'LineWidth',1.), hold on %// super low
% loglog(x1,abs(a_SGH_C33_norm),':','Color',"k",'LineWidth',2), hold on
% loglog(x1,abs(a_SGH_S31_norm),'--','Color',"k",'LineWidth',0.5), hold on
% loglog(x1,abs(a_SGH_S32_norm),'-square','Color',"k",'LineWidth',0.1,'MarkerSize',2.15), hold on
% loglog(x1,abs(a_SGH_S33_norm),'-+','Color',"k",'LineWidth',0.1,'MarkerSize',1.5), hold on
% 
% loglog(x1,abs(a_SGH_J4_norm),'Color',"#7E2F8E",'LineWidth',1.5), hold on
% loglog(x1,abs(a_SGH_J5_norm),':','Color',"#7E2F8E",'LineWidth',2.15), hold on
% loglog(x1,abs(a_SGH_J6_norm),'-.','Color',"#7E2F8E",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Sun_norm),'--','Color',"#D95319",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Earth_perilune_norm),'Color',"#D95319",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Earth_apolune_norm),'Color',"#D95319",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Planets_norm),':','Color',"#D95319",'LineWidth',2.15), hold on
% loglog(x1,abs(a_SRP_norm),'Color',"#4DBEEE",'LineWidth',1.5), hold on
% loglog(x1,abs(a_REL_norm),'Color',"#0072BD",'LineWidth',1.5) , hold on
% loglog(x1,abs(a_Solid_Tides_perilune_norm),'Color',"#77AC30",'LineWidth',1.5) , hold on
% loglog(x1,abs(a_Solid_Tides_apolune_norm),'Color',"#77AC30",'LineWidth',1.5) , hold on
% 
% grid minor
% xlabel(ax1, "\(r/R_{Moon}\)", 'Interpreter', 'latex', 'FontSize', 13)
% ylabel(ax1, 'Acceleration - \([km/{s^2}]\)', 'Interpreter', 'latex', 'FontSize', 13)
% ax1.XAxisLocation = 'bottom';
% ax1.YAxisLocation = 'left';
% %xlim(ax1, [x1(1) x1(end)])
% ylim(ax1, [1e-18 1e-2])
% 
% % Set x-axis limits for ax2 to match ax1
% xlim(ax2, [x2(1) x2(end)]);
% 
% % Description on plot
% xline(45, '--', "Hill's Sphere", 'LabelHorizontalAlignment', 'right', 'FontSize', 15, 'Interpreter', 'latex');
% xline(2, '--', "Laplace Radius", 'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'bottom', 'FontSize', 15, 'Interpreter', 'latex');
% %1.821 when lat = 0 ie equatorial orbit -> alt = 3165m
% %1.586 when lat = pi/4: all those results match my curve of the evolution
% %OR 1.72 when lat = pi/4: -> alt = 2989m
% 
% %of the Laplace Plane wrt Latitude (see graph called Laplace Plane)
% %Detail for the Hill's sphere: using the thumb rule: R_H =
% %a*(mass_moon/(mass_moon+mass_earth))^(1/3) = 61273 km = 35.25 R_moon (this is what has
% %been used here)
% %R_H = (mu_moon/mu_earth)^(2/5)*384400 = 66183 km = 38.08 R_moon (a bit too much) ---> to be found and proven (only got
% %from Aaron)
% %Using my Hill_Radius Code: finding the precise distance where the third
% %body pert (the Earth) is more important than the grav of the Moon: this
% %give a distance of 6.418974418974419e+07 m = 36.9331 R_moon
% 
% % Adjusting x-axis ticks to align with vertical lines
% set(ax1, 'TickLabelInterpreter', 'latex');
% set(ax2, 'TickLabelInterpreter', 'latex');
% ax1.FontSize = 15;
% ax2.FontSize = 15;
% xticks(ax1, [1, 2, 3, 4, 5, 10, 15, 20, 25, 30, 40,50]);
% xticks(ax2, [0,1738, 3000, 5000,7000,10000, 15000, 20000, 30000, 40000, 50000 65000 80000]);
% 
% legend(ax1,{'GM','J2','C21','S21','S22','J3','C31','C33','S31','S32','S33','J4','J5','J6','Sun','Earth Max','Earth Min','Planets','SRP','Relativity','Solid Tides Max','Solid Tides Min'},'Location','northeastoutside','Interpreter','latex');
% title(ax2,'Accelerations in the EMDS','Interpreter','latex','FontSize',15)



%% Best Graph with everything
% close(figure(1));figure(1);
% x1 = (d*1e3/radius_moon);
% x2 = d-radius_moon*1e-3;
% %Figure details
% t = tiledlayout(1,1);
% %----- Second Plot ------------
% ax2 = axes(t);
% ax2.Color = 'none';
% loglog(x2,linspace(1,1,length(d)),'Color',[1 1 1])%to get the x-axis right but not interesting at all (that is why the 1e100)
% ax2.XAxisLocation = 'top';
% ax2.YAxis.Visible = 'off';
% xlabel(ax2,'Altitude - [m]','Interpreter','latex','FontSize',13)
% ax2.XAxis.FontSize=6;
% ax2.XLabel.FontSize=11;
% xticks(ax2,[0,1000,2756,20000,36000,64200])
% xtickangle(ax2,45)
% 
% ax1 = axes(t);
% %------ First Plot----------
% %Start inserting the data
% loglog(x1,abs(a_2BP),'red','LineWidth',1.5), hold on
% 
% loglog(x1,abs(a_SGH_radial_J2),'Color',"#FF00FF",'LineWidth',1.5), hold on
% loglog(x1,abs(a_SGH_radial_C21),'-.','Color',"#FF00FF",'LineWidth',0.5), hold on
% %was deleted
% %loglog(x1,abs(a_SGH_radial_C22),':','Color',"#FF00FF",'LineWidth',1), hold on %// super low   
% loglog(x1,abs(a_SGH_radial_S21),':','Color',"#FF00FF",'LineWidth',2), hold on
% loglog(x1,abs(a_SGH_radial_S22),'--','Color',"#FF00FF",'LineWidth',0.5), hold on
% 
% loglog(x1,abs(a_SGH_radial_J3),'Color',"k",'LineWidth',1.5), hold on
% loglog(x1,abs(a_SGH_radial_C31),'-.','Color',"k",'LineWidth',0.5), hold on
% %was deleted
% %loglog(x1,abs(a_SGH_radial_C32),':','Color',"k",'LineWidth',1.), hold on %// super low
% loglog(x1,abs(a_SGH_radial_C33),':','Color',"k",'LineWidth',2), hold on
% loglog(x1,abs(a_SGH_radial_S31),'--','Color',"k",'LineWidth',0.5), hold on
% loglog(x1,abs(a_SGH_radial_S32),'-square','Color',"k",'LineWidth',0.1,'MarkerSize',2.15), hold on
% loglog(x1,abs(a_SGH_radial_S33),'-+','Color',"k",'LineWidth',0.1,'MarkerSize',1.5), hold on
% 
% loglog(x1,abs(a_SGH_radial_J4),'Color',"#7E2F8E",'LineWidth',1.5), hold on
% loglog(x1,abs(a_SGH_radial_J5),':','Color',"#7E2F8E",'LineWidth',2.15), hold on
% loglog(x1,abs(a_SGH_radial_J6),'-.','Color',"#7E2F8E",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Sun),'--','Color',"#D95319",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Earth),'Color',"#D95319",'LineWidth',1.5), hold on
% loglog(x1,abs(a_PM_Planets),':','Color',"#D95319",'LineWidth',2.15), hold on
% loglog(x1,abs(a_SRP),'Color',"#4DBEEE",'LineWidth',1.5), hold on
% loglog(x1,abs(a_REL),'Color',"#0072BD",'LineWidth',1.5) , hold on
% loglog(x1,abs(a_Solid_Tides(1,:)),'Color',"#77AC30",'LineWidth',1.5) , hold on
% %loglog(x1,abs(a_Albedo),'Color',"#77AC30",'LineWidth',1.5) , hold on
% grid on
% %Axis management
% %Latex - but not the best apparently
% % xlabel(ax1,"\(\frac{r}{R_{moon}}\)",'Interpreter','latex','FontSize',13)
% % ylabel(ax1,'\(Acceleration - [\frac{m}{s^2}]\)','Interpreter','tex')
% 
% xlabel(ax1,"r/R_{Moon}",'Interpreter','tex','FontSize',13)
% ylabel(ax1,'Acceleration - [m/{s^2}]','Interpreter','tex','FontSize',13)
% ax1.XAxisLocation = 'bottom';
% ax1.YAxisLocation = 'left';
% xlim(ax1,[x1(1) x1(end)])
% ylim(ax1,[1e-15 2])
% xticks(ax1,[1,2,3,4,5,10,15,20,25,30,40])
% %Description on plot
% xline(36.93,'--',"Hill's Sphere",'LabelHorizontalAlignment','right','FontSize',9,'Interpreter','latex');
% xline(1.821,'--',"Laplace Plane",'LabelHorizontalAlignment','right','LabelVerticalAlignment','bottom','FontSize',9,'Interpreter','latex');
% %1.821 when lat = 0 ie equatorial orbit
% %1.586 when lat = pi/4: all those results match my curve of the evolution
% %of the Laplace Plane wrt Latitude (see graph called Laplace Plane)
% %Detail for the Hill's sphere: using the thumb rule: R_H =
% %a*(mass_moon/(mass_moon+mass_earth))^(1/3) = 61273 km = 35.25 R_moon (this is what has
% %been used here)
% %R_H = (mu_moon/mu_earth)^(2/5)*384400 = 66183 km = 38.08 R_moon (a bit too much) ---> to be found and proven (only got
% %from Aaron)
% %Using my Hill_Radius Code: finding the precise distance where the third
% %body pert (the Earth) is more important than the grav of the Moon: this
% %give a distance of 6.418974418974419e+07 m = 36.9331 R_moon
% % text(7.5,0.1,'GM','Interpreter','latex')
% % text(7.5,0.001,'Earth','Interpreter','latex')
% % text(7.5,5e-6,'Sun','Interpreter','latex')
% % text(1.3,8e-4,'J2','Interpreter','latex')
% % text(18,1e-7,'SRP','Interpreter','latex')
% % text(23,1e-10,'Planets','Interpreter','latex')
% % text(9,3e-9,'J3','Interpreter','latex')
% % text(13,3e-12,'J4','Interpreter','latex')
% % text(2,1e-8,'J5','Interpreter','latex')
% % text(5,1e-9,'J6','Interpreter','latex')
% % text(3,5e-13,'Relativity','Interpreter','latex')
% % text(1.65,3e-10,'MARP','Interpreter','latex')
% 
% 
% % ax2.xline(60000)
% 
% % ax2.Color = 'none';
% %Legend
% legend(ax1,{'GM','J2','C21','S21','S22','J3','C31','C33','S31','S32','S33','J4','J5','J6','Sun','Earth','Planets','SRP','Relativity','Solid Tides'},'Location','northeastoutside');
% title(ax2,'Accelerations in Cislunar environment','Interpreter','latex','FontSize',13)


%% Plot using period ratio (T/Tearth) + distance ratio (r/rMoon)

close(figure(1));
figure(1);
x1 = (d / radius_moon_km);

% Compute spacecraft period and period ratio for top axis
period_earth = 27.3 * 86400; % sec
period_sc    = 2*pi * sqrt((d).^3 / mu_moon_km3); % sec (vectorized over d in km)
period_ratio = period_sc / period_earth;           % dimensionless ratio T_sc / T_Earth

% Figure details
t = tiledlayout(1, 1);

% ----- Second Plot (Top Axis: Period Ratio) ------------
ax2 = axes(t);
ax2.Color = 'b';
ax2.XAxis.Scale = 'log';
ax2.XAxisLocation = 'top';
ax2.YAxis.Visible = 'off';
xlabel(ax2, 'Period ratio: $T / T_{\oplus}$', 'Interpreter', 'latex')
xtickangle(ax2, 45)

% ------ First Plot (Bottom Axis: r/R_Moon) ----------
ax1 = axes(t);
% Linking position of both axes
linkprop([ax1, ax2], {'Units', 'Position', 'ActivePositionProperty'});

% Start inserting the data
loglog(x1,abs(a_2BP),'red','LineWidth',1.5), hold on

loglog(x1,abs(a_SGH_J2_norm),'Color',"#FF00FF",'LineWidth',1.5), hold on
loglog(x1,abs(a_SGH_C21_norm),'-.','Color',"#FF00FF",'LineWidth',0.5), hold on
loglog(x1,abs(a_SGH_S21_norm),':','Color',"#FF00FF",'LineWidth',2), hold on
loglog(x1,abs(a_SGH_S22_norm),'--','Color',"#FF00FF",'LineWidth',0.5), hold on

loglog(x1,abs(a_SGH_J3_norm),'Color',"k",'LineWidth',1.5), hold on
loglog(x1,abs(a_SGH_C31_norm),'-.','Color',"k",'LineWidth',0.5), hold on
loglog(x1,abs(a_SGH_C33_norm),':','Color',"k",'LineWidth',2), hold on
loglog(x1,abs(a_SGH_S31_norm),'--','Color',"k",'LineWidth',0.5), hold on
loglog(x1,abs(a_SGH_S32_norm),'-square','Color',"k",'LineWidth',0.1,'MarkerSize',2.15), hold on
loglog(x1,abs(a_SGH_S33_norm),'-+','Color',"k",'LineWidth',0.1,'MarkerSize',1.5), hold on

loglog(x1,abs(a_SGH_J4_norm),'Color',"#7E2F8E",'LineWidth',1.5), hold on
loglog(x1,abs(a_SGH_J5_norm),':','Color',"#7E2F8E",'LineWidth',2.15), hold on
loglog(x1,abs(a_SGH_J6_norm),'-.','Color',"#7E2F8E",'LineWidth',1.5), hold on
loglog(x1,abs(a_PM_Sun_norm),'--','Color',"#D95319",'LineWidth',1.5), hold on
loglog(x1,abs(a_PM_Earth_perilune_norm),'Color',"#D95319",'LineWidth',1.5), hold on
loglog(x1,abs(a_PM_Earth_apolune_norm),'Color',"#D95319",'LineWidth',1.5), hold on
loglog(x1,abs(a_PM_Planets_norm),':','Color',"#D95319",'LineWidth',2.15), hold on
loglog(x1,abs(a_SRP_norm),'Color',"#4DBEEE",'LineWidth',1.5), hold on
loglog(x1,abs(a_REL_norm),'Color',"#0072BD",'LineWidth',1.5) , hold on
loglog(x1,abs(a_Solid_Tides_perilune_norm),'Color',"#77AC30",'LineWidth',1.5) , hold on
loglog(x1,abs(a_Solid_Tides_apolune_norm),'Color',"#77AC30",'LineWidth',1.5) , hold on

grid minor
xlabel(ax1, '$r/R_{Moon}$', 'Interpreter', 'latex', 'FontSize', 13)
ylabel(ax1, 'Acceleration - $[km/{s^2}]$', 'Interpreter', 'latex', 'FontSize', 13)
ax1.XAxisLocation = 'bottom';
ax1.YAxisLocation = 'left';
ylim(ax1, [1e-18 1e-2])
xlim([1 55])
% Set top axis (ax2) limits to match the period ratio range of d
xlim(ax2, [period_ratio(1), period_ratio(end)]);

% Vertical reference lines
xline(45, '--', "Hill's Radius", 'LabelHorizontalAlignment', 'right', 'FontSize', 15, 'Interpreter', 'latex');
xline(2,  '--', "Laplace Radius", 'LabelHorizontalAlignment', 'right', 'LabelVerticalAlignment', 'bottom', 'FontSize', 15, 'Interpreter', 'latex');

% Axis formatting
set(ax1, 'TickLabelInterpreter', 'latex');
set(ax2, 'TickLabelInterpreter', 'latex');
ax1.FontSize = 15;
ax2.FontSize = 15;

addlistener(ax1, 'XLim', 'PostSet', @(~,~) syncTopAxis(ax1, ax2, x1, period_ratio));

xticks(ax1, [1, 2, 3, 4, 5, 10, 15, 20, 25, 30,45]);
%xticks(ax2, [3e-3,4e-3, 5e-3, 1e-2, 5e-2, 1e-1, 5e-1, 1, 5]); % period ratio ticks

legend(ax1, {'GM','J2','C21','S21','S22','J3','C31','C33','S31','S32','S33', ...
    'J4','J5','J6','Sun','Earth Max','Earth Min','Planets','SRP','Relativity', ...
    'Solid Tides Max','Solid Tides Min'}, ...
    'Location','northeastoutside','Interpreter','latex');

title(ax2, ['Accelerations in the EMDS - ',plot_type,' ',spacecraft_position], 'Interpreter', 'latex', 'FontSize', 15)




%%
function syncTopAxis(ax1, ax2, x1, period_ratio)
    xlims = ax1.XLim;
    new_xlim = interp1(x1, period_ratio, xlims, 'linear', 'extrap');
    xlim(ax2, new_xlim);
end






