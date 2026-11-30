clear;
close all;
clc;

%% input parameters of your planet

R1 = 6371*1e3;
R2 = 0;
G = 6.6743e-11;

rho_0 = 5515;

%% Constructing the upward integration loop

% initialise your variables
Dr = 10;
M0 = 0;
r0 = 0;
g0 = 0;

Interior = zeros(length(1:R1/Dr),4);

% perform the upward loop
for ii = 1:R1/Dr
    r  = r0 + Dr;
    M  = M0 + 4*pi*rho_0*r^2*Dr;
    g = G*M/r^2;

    Interior(ii,1) = r;
    Interior(ii,2) = M;
    Interior(ii,3) = g;

    M0 = M;
    r0 = r;
end

%% verification
M_theoretical = 4/3*pi*R1^3*rho_0;

disp(['Theoretical mass is ' num2str(M_theoretical) ' kg'])
disp(['Numerical mass is ' num2str(M) ' kg'])
disp('----------------------------------------------')
disp(['Difference is ' num2str(M_theoretical-M) ' kg'])
disp(['Which is ' num2str((M_theoretical-M)/M_theoretical*100) ' percent'])

%% Constructing the downward integration loop

% initialise
p0 = 0;

% perform the upward loop
for ii = 1:R1/Dr
    p = p0 + rho_0*Interior(R1/Dr-(ii-1),3)*Dr;
    p0 = p;
    Interior(R1/Dr-(ii-1),4) = p;
end

%% verification
Pc = 3*G*M^2/(8*pi*R1^4); % from PS1 lectures

disp(['Theoretical Pressure is ' num2str(Pc) ' Pa'])
disp(['Numerical Pressure is ' num2str(p) ' Pa'])
disp('----------------------------------------------')
disp(['Difference is ' num2str(Pc-p) ' Pa'])
disp(['Which is ' num2str((Pc-p)/Pc*100) ' percent'])

%% plotting the 1D profiles of a planet with homogeneous denisty

bb = 18;

rho = rho_0.*ones(size(Interior(:,4)));

% plot figure
figure
subplot(2,2,1)
plot(Interior(:,2)./1e23,Interior(:,1)./1e3,'b','LineWidth',4)
xlabel('Integrated Mass (10^{23} kg)','FontSize',bb)
ylabel('Radius (km)','FontSize',bb)
set(gca,'FontSize',bb)
subplot(2,2,2)
plot(Interior(:,3),Interior(:,1)./1e3,'r','LineWidth',4)
xlabel('Gravity (m/s^2)','FontSize',bb)
ylabel('Radius (km)','FontSize',bb)
title('Homogeneous density planet','FontSize',bb)
set(gca,'FontSize',bb)
subplot(2,2,3)
plot((Interior(:,4))./1e9,Interior(:,1)./1e3,'k','LineWidth',4)
xlabel('Pressure (GPa)','FontSize',bb)
ylabel('Radius (km)','FontSize',bb)
set(gca,'FontSize',bb)
subplot(2,2,4)
plot(rho,Interior(:,1)./1e3,'g','LineWidth',4)
xlabel('Density (kg/m^3)','FontSize',bb)
ylabel('Radius (km)','FontSize',bb)
set(gca,'FontSize',bb)