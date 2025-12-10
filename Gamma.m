function y=Gamma(roulr,k1)%用受体键面密度表示黏附能
global  roug gammac;
k2=0.5*1e-9/1e-6;
k2=k2*1.5;
l1=10e-9;
l2=22e-9;
% gammac=5.5e-5;
% gammac=3.81583805982581e-10;
y=0.5*k1.*k2.*roulr.*roug./(roulr.*k1+roug.*k2).*(l2-l1).^2+gammac;
% y=0.5*k1.*k2.*roulr.*roug./(roulr.*k1+roug.*k2).*(l2-l1).^2;
end