%--------------------------------------------------------------------
%FUNCTION: SGH_Component
%
%Radial component acc from Spherical Gravital Harmonic Model - by component
%
%
%Inputs:
%   Harmonic_mat    Harmonics matrix of the studied (only zonal, only
%                   tesseral or both (sectionnal)) harmonics (size:
%                   degree x order)
%   r_moon          moon radius (m)
%   mu_moon         grav parameter (m^3/s^2)
%   r_vec           position vector (of an equatorial-circular orbit) [m]
%   type_coeff      "C","S"
% 
% Output:
%   a_SGH_radial         acc due to the studied Harmonics ALONE (m^3/s^2) in
%                   radial direction !! 
% 
% Ref: "Spherical Harmonics Representation of the Gravity Field Potential" - NASA
% 
% Last modified: 20-Nov-2023 Louis Carton
%---------------------------------------------------------------------


%------------------- VERSION 1: The latitude is fixed in this code --------
function [a_SGH_total] = SGH_Component(Harmonic_mat,radius_moon,mu_moon,r_BF,type_coeff,N)

%----------------------------------------
% Verified Version (in general setting)
%----------------------------------------
[degree, order] = size(Harmonic_mat);


if strcmp(type_coeff,'C')
    C = [Harmonic_mat zeros(degree,degree-order)];
    S = zeros(degree,degree);
elseif strcmp(type_coeff,'S')
    C = zeros(degree,degree);
    S = [Harmonic_mat zeros(degree,degree-order)];
end


%Get position in matrix of all the coeff that are different than 0 
[i,j] = find(Harmonic_mat);

% Auxiliary quantities - spherical coordinates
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

n=i-1;
m=j-1;
if m==0
    ax = ax + mu_moon/radius_moon^2 * N(n+1,1)/N(n+2,2) * (-C(n+1,1)*M(n+2,2));
    ay = ay + mu_moon/radius_moon^2 * N(n+1,1)/N(n+2,2) * (-C(n+1,1)*W(n+2,2));
    az = az + mu_moon/radius_moon^2 * N(n+1,1)/N(n+2,1) * (n+1) * (-C(n+1,1)*M(n+2,1));

else
    ax = ax + 0.5*mu_moon/radius_moon^2 * ( N(n+1,m+1)/N(n+2,m+2) * (-C(n+1,m+1)*M(n+2,m+2) - S(n+1,m+1)*W(n+2,m+2)) +...
        factorial(n-m+2)/factorial(n-m) * N(n+1,m+1)/N(n+2,m) * (+C(n+1,m+1)*M(n+2,m) + S(n+1,m+1)*W(n+2,m)) );

    ay = ay + 0.5*mu_moon/radius_moon^2 * (N(n+1,m+1)/N(n+2,m+2) * (-C(n+1,m+1)*W(n+2,m+2) + S(n+1,m+1)*M(n+2,m+2)) +...
        factorial(n-m+2)/factorial(n-m) * N(n+1,m+1)/N(n+2,m) * (-C(n+1,m+1)*W(n+2,m) + S(n+1,m+1)*M(n+2,m)));

    az = az + mu_moon/(radius_moon^2) * N(n+1,m+1)/N(n+2,m+1) * (n-m+1)*(-C(n+1,m+1)*M(n+2,m+1) - S(n+1,m+1)*W(n+2,m+1));
end

a_SGH_radial = ax; 
a_SGH_total = [ax ay az]';

%-------------------------
% Version Originale 
%-------------------------
% r = r_BF;        % distance 
% lat = 0; %because we are looking at equatorial orbit // asin(r_vec(3)/r); %from spherical coordinates
% %Since we are studying an equatorial orbit, the lat should be equal to 0
% %No need fot the longitude since we are studying the zonal harmonics // lon = pi/4;% so that I am oriented in the X direction // because atan2(r_vec(2),r_vec(1)); %from spherical coordinates
% %For the cases when m is not equal to 0 we need to define the longitude as
% %we will have some terms in cos(m*lon) and sin(m*lon)
% lon = 0;
% 
% [degree, order] = size(Harmonic_mat);
% 
% %------------------
% %Compute the Normalized Associated Legendre Functions
% %------------------
% [P_bar] = NALF(degree-1,order-1,lat);
% 
% %------------------
% %Compute the acceleration from the specific term
% %------------------
% %Get position in matrix of all the coeff that are different than 0 
% [n,m] = find(Harmonic_mat);
% 
% if strcmp(type_coeff,'C')
%     a_SGH_radial = -mu_moon/r^2*(n)*(radius_moon/r)^(n-1)*P_bar(n,m)*Harmonic_mat(n,m)*cos((m-1)*lon);
% 
% elseif strcmp(type_coeff,'S')
%     a_SGH_radial = -mu_moon/r^2*(n)*(radius_moon/r)^(n-1)*P_bar(n,m)*Harmonic_mat(n,m)*sin((m-1)*lon);
% 
% end
end

















