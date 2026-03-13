%--------------------------------------------------------------------
%FUNCTION: Solid_Tides_Component
%
%Radial component acc from Solid Tides Model - by component
%
%
%Inputs:
%   Tides_mat    Harmonics matrix of the studied (only zonal, only
%                   tesseral or both (sectionnal)) harmonics (size:
%                   degree x order)
%   r_moon          moon radius (m)
%   mu_moon         grav parameter (m^3/s^2)
%   r_vec           position vector (of an equatorial-circular orbit) [m]
% 
% Output:
%   a_SGH_radial         acc due to the studied Harmonics ALONE (m^3/s^2) in
%                   radial direction !! 
% 
% Ref: "Spherical Harmonics Representation of the Gravity Field Potential" - NASA
% 
% Last modified: 20-Nov-2023 Louis Carton
%---------------------------------------------------------------------

function [a_Solid_Tides] = Solid_Tides_Component(radius_moon,mu_moon,r_BF,r_earth_MoonFixed,mu_earth,r_sun_MoonFixed,mu_sun,N)

%------------------------------------------------
%----- Compute the Solid Tides Coefficients -----
%------------------------------------------------
degree = 3;
order = 3;

% a_Solid_Tides = zeros(degree+1,order+1);
Corr_C = zeros(degree+1,order+1);
Corr_S = zeros(degree+1,order+1);

%---------------------------------------
% Compute the matrix of Coeff corrections
%---------------------------------------

%Love number coeff ref: https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1/grail_1001/shadr/gggrx_0660pm_sha.lbl
k(2) = 0.02427; 
k(3) = 0.007342;

%Need the latitude and longitude of the bodies causing the Tides wrt to the
%central body (i.e the moon) 
r_earth = norm(r_earth_MoonFixed);
lat_earth = asin(r_earth_MoonFixed(3)/r_earth); %from spherical coordinates
lon_earth = atan2(r_earth_MoonFixed(2),r_earth_MoonFixed(1)); %from spherical coordinates

r_sun = norm(r_sun_MoonFixed);
lat_sun = asin(r_sun_MoonFixed(3)/r_sun); %from spherical coordinates
lon_sun = atan2(r_sun_MoonFixed(2),r_sun_MoonFixed(1)); %from spherical coordinates

[M_earth,W_earth] = Normalized_Functions_Enhanced_parfor(degree,order,lat_earth,lon_earth,r_earth,radius_moon);
[M_sun,W_sun] = Normalized_Functions_Enhanced_parfor(degree,order,lat_sun,lon_sun,r_sun,radius_moon);

%Tides produced by both Earth and Sun
for n=2:3
    for m=0:n
        Corr_C(n+1,m+1) = k(n)/(2*n+1) * ( (mu_earth/mu_moon)*M_earth(n+1,m+1) + (mu_sun/mu_moon)*M_sun(n+1,m+1) );
        Corr_S(n+1,m+1) = k(n)/(2*n+1) * ( (mu_earth/mu_moon)*W_earth(n+1,m+1) + (mu_sun/mu_moon)*W_sun(n+1,m+1) );
    end
end


%----------------------------------------------------------------------
%Compute the acceleration from the Corrected GSH due to the Solid Tides
%----------------------------------------------------------------------

r = norm(r_BF);        % distance 
% lat = pi/4; %from spherical coordinates
% lon = pi/4;
lat = asin(r_BF(3)/r); %from spherical coordinates
lon = atan2(r_BF(2),r_BF(1)); %from spherical coordinates

%degree,order,lat,lon,r

[M,W] = Normalized_Functions_Enhanced_parfor(degree,order,lat,lon,r,radius_moon);

ax = 0;
ay = ax;
az = ax;

for n=2:3
    for m=0:n
        if m==0
            ax = ax + mu_moon/radius_moon^2 * N(n+1,1)/N(n+2,2) * (-Corr_C(n+1,1)*M(n+2,2));
            ay = ay + mu_moon/radius_moon^2 * N(n+1,1)/N(n+2,2) * (-Corr_C(n+1,1)*W(n+2,2));
            az = az + mu_moon/radius_moon^2 * N(n+1,1)/N(n+2,1) * (n+1) * (-Corr_C(n+1,1)*M(n+2,1));

        else
            ax = ax + 0.5*mu_moon/radius_moon^2 * ( N(n+1,m+1)/N(n+2,m+2) * (-Corr_C(n+1,m+1)*M(n+2,m+2) - Corr_S(n+1,m+1)*W(n+2,m+2)) +...
                factorial(n-m+2)/factorial(n-m) * N(n+1,m+1)/N(n+2,m) * (+Corr_C(n+1,m+1)*M(n+2,m) + Corr_S(n+1,m+1)*W(n+2,m)) );

            ay = ay + 0.5*mu_moon/radius_moon^2 * (N(n+1,m+1)/N(n+2,m+2) * (-Corr_C(n+1,m+1)*W(n+2,m+2) + Corr_S(n+1,m+1)*M(n+2,m+2)) +...
                factorial(n-m+2)/factorial(n-m) * N(n+1,m+1)/N(n+2,m) * (-Corr_C(n+1,m+1)*W(n+2,m) + Corr_S(n+1,m+1)*M(n+2,m)));

            az = az + mu_moon/(radius_moon^2) * N(n+1,m+1)/N(n+2,m+1) * (n-m+1)*(-Corr_C(n+1,m+1)*M(n+2,m+1) - Corr_S(n+1,m+1)*W(n+2,m+1));
        end
    end
end

a_Solid_Tides = [ax ay az]';





% r_norm = norm(r_BF);        % distance 
% lat = pi/2; %because we are looking at equatorial orbit // asin(r_vec(3)/r); %from spherical coordinates
% %No need fot the longitude since we are studying the zonal harmonics // lon = pi/4;% so that I am oriented in the X direction // because atan2(r_vec(2),r_vec(1)); %from spherical coordinates
% %Since we are studying an equatorial orbit, the lat should be equal to 0
% lon = pi/4; %killing the tesseral terms 
% 
% [P_bar] = NALF(degree,order,lat);
% 
% for n = 2:3
%         a_Solid_Tides(n) = -mu_moon/r_norm^2*(n)*(radius_moon/r_norm)^(n-1)*P_bar(n,1)*Corr_C(n+1,1)*cos((m-1)*lon);
% end


end

















