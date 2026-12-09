function [T, R] = orbit_decay(a)
% a = start altitude in meters, orbit_decay(350e3)

Re=6371e3;
r0=a+Re;
A=1;
% point mass for simple modelling, considering cross-sectional area as 1

m=250;

p0=9.518e-12; %initial air density

C_D=2.2; 

B=C_D*A/m;
G=6.67 * 10^-11;
M= 5.9722 * 10^24;
dt=60; % 60 second intervals of calculation 
t=0;
r=r0;
h=r-Re;  % h is a variable, it starts the same as altitude but the --
%altitude is changing
T=t;
R=r;
theta=0;
TH=theta;
while h>150e3 % stops at 150km 
    p=p0*exp(-(h-350e3)/53.3e3); % changing air density 
    drdt=-p*B*sqrt(G*M*r);% rate of change of radius
    r=r+drdt*dt;
    h=r-Re;
    t=t+dt;
    T(end+1)=t; % T, R, and TH are lists that grow every loop iteration 
    R(end+1)=r;
    v=sqrt(G*M/r); % vis-viva theorem for orbital speed
    dthetadt=v/r; %angular velocity 
    theta=theta+dthetadt*dt; 
    TH(end+1)=theta;
end

k = T > T(end) - 0.5*86400;      % last 12 hours only as 0.5*86400 is 12 hours in seconds
%last 12 hours are the most noticeable, other hours are too closely packed-
%together 
polarplot(TH(k), (R(k)-Re)/1e3); % R is back to km 
rlim([140 170]);


