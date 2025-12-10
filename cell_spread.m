clear all
close all
% Gamma0=tension0*(1-cos(y0(6)));%黏附能
global k tension_cortex a b k_ex k_en R T sc alpha beta gamma TC TS pi_c r_vesicle miu ES roug gammac s1 s2;
alpha=1*1e-9;beta=1*4e-5;gamma=1*1e-17;TC=4e-4;TS=12e-4;pi_c=3e10;r_vesicle=0.1e-6;

%系统参数
k=3e-3; 
tension_cortex=-0.5e-4;
a=5.5e-4;b=1e-4;
%基底力学参数
miu=0.5; 
ES=1e0;
roug=3.5e16*0.8;%原本是3.5e15
% roug=3.5e15;
gammac=1e-6;
%%胞吞胞吐参数设置
  
k_ex=linspace(1e-3,1e-2,20);k_en=5e2*k_ex;
% k_ex=1e-3;k_en=5e2*k_ex;

% 初始参数
R=8.314;T=300;


% y0=[2.20243412386082e-15	4.41629280377089e-13	262.218145247486	6.18144797818647e-10	3.55484118944885e-06	0.454855957572951	0];

% y0=[2.20364586722712e-15	4.41872257704583e-13	260.704271023853	6.18335036864223e-10	3.55512884883074e-06	0.454806252628699	0];

% y0=[1.50633933874642e-15	3.02058243151973e-13	274.768630524846	6.17321639558014e-10	3.16249030331512e-06	0.459566106508543	0];%k=3e-2，gammac=5.5e-5,sc=1.328*s_ref;时
% y0=[2.21420352724394e-15	4.43988568174840e-13	396.915711324283	6.01972184691823e-10	4.93616362046113e-07	0.0610871220332872	0];%k=3e-3，gammac=1e-6时
y0=[2.21555654720790e-15	4.44260643913689e-13	260.783349070565	6.19079081859991e-10	4.91322980504680e-07	0.0607905611860187	0];

S_radio=(area_eff(y0(5),y0(6))+pi*y0(5)^2)./y0(4);%sc为本构转变面积
% s2=1.4*sc;
% s1=1.0*sc;

volume0=volume(y0(5),y0(6));
s_ref0=y0(4);
tension0=M_tension(area_eff(y0(5),y0(6))+pi*y0(5)^2,tension_cortex,s_ref0);
k_1=k1(miu,ES);
% y0(7)=fanjiey07(k_1, tension0,y0(6));
Gamma00=Gamma(y0(7),k_1);
Gamma_young=tension0*(1-cos(y0(6)));

ess=Gamma(y0(7),k_1)/tension0/(1-cos(y0(6)))-1;
ess2=y0(1)/volume(y0(5),y0(6))-1;
l0=Length(y0(7),k_1);%等效弹簧拉伸长度
l1=10e-9;
f0=k_1*(l0-l1);
% v1=k_on(l0)*(5e163-y0(7))-k_off(f0 )*y0(7);


%微分项矩阵设置
M = eye(7);
M(5,5)=0;
M(6,6)=0;
% 使用ode15s求解器
tend=100*60;
tspan=[0 tend];
% % % % %求解容差设置
options = odeset('Mass',M,'AbsTol',1e-20,MaxStep=60);
% options = odeset('Mass',M);
% pi_out=osmotic_pressure(t);
pi_out=0.5e6;
%有渗透压冲击
% [t, y] =ode15s(@(t,y) function_spread(t,y,1.25*y(4),Gamma0,osmotic_pressure(t)), tspan, y0,options);

%正常铺展
% [t2, y2] =ode15s(@(t1,y1) function_spread(t1,y1,1.25*y1(4),pi_out,i,j,miu,ES0(m)), tspan, y0,options);
% % % [t1, y1] =ode15s(@(t1,y1) function_spread(t1,y1,1.25*y1(4),osmotic_pressure(t1-20*60),1,1,miu,ES), tspan, y0,options);
i=1;j=1;
ES0=10.^linspace(0,10,24);
stable_value=zeros(size(ES0,2),7);
stable_volume=zeros(1,size(ES0,2));%稳定体积以及稳定时间
stable_volume_eff=zeros(1,size(ES0,2));%判断失稳状况
stable_ion=zeros(1,size(ES0,2));%稳定离子数以及稳定时间
stable_m=zeros(1,size(ES0,2));%稳定囊泡数以及稳定时间
stable_sref=zeros(1,size(ES0,2));%稳定参考面积（无张力膜面积）以及稳定时间
stable_r=zeros(1,size(ES0,2));%稳定黏附半径以及稳定时间
stable_sita=zeros(1,size(ES0,2));%稳定接触角以及稳定时间
stable_Gamma=zeros(1,size(ES0,2));%稳定黏附能以及稳定时间
stable_exdocy=zeros(1,size(ES0,2));%稳定黏附能以及稳定时间
for m=1:1:size(ES0,2)
    % if ES0(m)<8000
    %     tend=300*60;
    %     tspan=[0 tend];
    % else
    %     tend=600*60;
    %     tspan=[0 tend];
    % end
    [t1, y1] =ode15s(@(t1,y1) function_spread(t1,y1,1.25*y1(4),pi_out,i,j,miu,ES0(m)), tspan, y0,options);
    t=t1;y=y1;
    stable_volume(m)=y1(end,1);
    %稳定离子数以及稳定时间
    stable_ion(m)=y1(end,2);
    %稳定囊泡数以及稳定时间
    stable_m(m)=y1(end,3);
    %稳定参考面积（无张力膜面积）以及稳定时间
    stable_sref(m)=y1(end,4);
    %稳定接触半径以及稳定时间
    stable_r(m)=y1(end,5);
    %稳定接触角以及稳定时间
    stable_sita(m)=y1(end,6);
    %稳定黏附能以及稳定时间
    stable_Gamma(m)=y1(end,7);
    %稳定胞吐数量以及稳定时间
    stable_exdocy(m)=y1(1,3)-y1(end,3);
    figure(1)
    plot(t1,y1(1,3)-y1(:,3),LineWidth=3);hold on;
    legend(num2str(log10(ES0')));
end
stable_value(:,1)=stable_volume';
stable_value(:,2)=stable_ion';
stable_value(:,3)=stable_m';
stable_value(:,4)=stable_sref';
stable_value(:,5)=stable_r';
stable_value(:,6)=stable_sita';
stable_value(:,7)=stable_Gamma';
stable_value(:,8)=stable_exdocy'./max(stable_exdocy);

figure
subplot(2,3,1)
semilogx(ES0,stable_volume*10^18,'r',LineWidth=3);hold on;
ylabel('$V (\mu m^3)$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 3; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,2)
semilogx(ES0,stable_ion,'r',LineWidth=3);hold on;
ylabel('$n(mol)$','FontSize',35,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = -13; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,3)
semilogx(ES0,stable_m,'r',LineWidth=3);hold on;
ylabel('$M$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 2; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,4)
semilogx(ES0,stable_sref*10^12,'r',LineWidth=3);hold on;
ylabel('$S_{ref}(\mu m^{2})$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 2; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,5)
semilogx(ES0,stable_r*10^6,'r',LineWidth=3);hold on;
ylabel('$radius (\mu m)$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 0; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,6)
semilogx(ES0,stable_sita,'r',LineWidth=3);hold on;
ylabel('$\theta(rad)$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 0; %常数3为指数值，改为0即不使用科学计数法



figure
%黏附键数量
subplot(2,3,1)
semilogx(ES0,stable_Gamma/50e16/6,'r',LineWidth=3);hold on;
ylabel('$\rho_{lr}$','FontSize',15,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
ax = gca;
% ax.YAxis.Exponent = 16; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,2)
%有效面积，比较其与s1、s2的大小关系，以便判断膜储层的展开情况
s_all=(area_eff(stable_r,stable_sita)+pi*stable_r.^2)*1e12;
semilogx(ES0,s_all,'r',LineWidth=3);hold on;
ylabel('$S_{eff}(\mu m^2)$','FontSize',35,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 2; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,3)
%tension最终情况
semilogx(ES0,M_tension(s_all,tension_cortex,stable_sref*1e12),'r',LineWidth=3);hold on;
ylabel('$M$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = -4; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,4)
%稳定调节时间
semilogx(ES0,stable_sref*10^12,'r',LineWidth=3);hold on;
ylabel('$S_{ref}(\mu m^{2})$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 2; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,5)
%水通量
semilogx(ES0,stable_r*10^6,'r',LineWidth=3);hold on;
ylabel('$radius (\mu m)$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 0; %常数3为指数值，改为0即不使用科学计数法

subplot(2,3,6)
%黏附能
semilogx(ES0,Gamma(stable_Gamma,k1(miu,ES0)),'r',LineWidth=3);hold on;
ylabel('$\Gamma (J m^-2)$','FontSize',10,'Interpreter','latex');
xlabel('\bf \sl Young modulus $(pa)$','FontSize',10,'Interpreter','latex');
set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
ax = gca;
ax.YAxis.Exponent = 0; %常数3为指数值，改为0即不使用科学计数法








% %%绘图
% s_forchioce1=abs(area_eff(y(:,5),y(:,6))+pi*y(:,5).^2-s1);
% [s11,II]=min(s_forchioce1);
% % II=floor(II*3.4);
% s_forchioce2=abs(area_eff(y(:,5),y(:,6))+pi*y(:,5).^2-s2);
% [s22,I]=min(s_forchioce2);
% % v = [t(I) min(y(:,4)); t(I)  max(y(:,4)); max(t) max(y(:,4));
% % max(t) min(y(:,4))]; f = [1 2 3 4];
% % patch('Faces',f,'Vertices',v,'FaceColor','red')
% 
% 
% figure
% y11(:,1)=1e18*y(:,1);
% % y11(:,1)=1e18*volume(y(:,5),y(:,6));
% n=1;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);%指数区域
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);%平台区域
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);%线性区域
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% y11(:,1)=1E18*y(:,1);
% plot(t./60,y11,LineWidth=3);hold on;
% % plot(t1./60,1E18*volume(y(:,5),y1(:,6)), 'b',LineWidth=3);
% % xticks(0:10:tend)
% ylabel('$V (\mu m^3)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% ax = gca;
% ax.YAxis.Exponent = 3; %常数3为指数值，改为0即不使用科学计数法
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% ylim([y_min 1*max(y11(:,n))]);
% 
% figure
% subplot(2,3,1)
% y11(:,1)=1e18*y(:,1);
% % y11(:,1)=1e18*volume(y(:,5),y(:,6));
% n=1;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);%指数区域
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);%平台区域
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);%线性区域
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% y11(:,1)=1E18*y(:,1);
% plot(t./60,y11,'r',LineWidth=3);hold on;
% % plot(t1./60,1E18*volume(y(:,5),y1(:,6)), 'b',LineWidth=3);
% % xticks(0:10:tend)
% ylabel('$V (\mu m^3)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% ax = gca;
% ax.YAxis.Exponent = 3; %常数3为指数值，改为0即不使用科学计数法
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% ylim([y_min 1*max(y11(:,n))]);
% 
% 
% subplot(2,3,2)
% y11(:,2)=y(:,2);
% n=2;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t./60,y(:,2),'r',LineWidth=3);hold on;
% % plot(t1./60,y1(:,2), 'b',LineWidth=3);
% hold on;
% % xticks(0:10:tend)
% ylabel('$n(mol)$','FontSize',35,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',35,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% subplot(2,3,3)
% y11(:,3)=y(:,3);
% n=3;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t./60,y(:,3),'r',LineWidth=3);hold on;
% % plot(t1./60,y1(:,3), 'b',LineWidth=3);hold on;
% % experiment_t=[0.69645	1.65853	2.67369	3.63909	4.63766	5.54998	6.59832	7.54713	8.50921	9.45802	10.57602];
% % experiment_M=[0.000814665 0.001159473 0.001487438 0.01895882 0.067305459 0.152275956 0.28571285 0.422723581 0.583264533 0.832149814 1];
% % plot(experiment_t,experiment_M, 'o',LineWidth=2);hold on;
% hold on;
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% ylabel('$M$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% ax = gca;
% ax.YAxis.Exponent = 2; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% 
% subplot(2,3,4)
% y11(:,4)=1e12*y(:,4);
% n=4;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t./60,1e12*y(:,4),'r',LineWidth=3);hold on;
% % plot(t1./60,1e12*y1(:,4), 'b',LineWidth=3);
% hold on;
% ylabel('$S_{ref}(\mu m^{2})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% ax = gca;
% ylim([y_min max(y11(:,n))+min(y11(:,n))-y_min]);
% ax.YAxis.Exponent = 2; %常数-3为指数值，改为0即不使用科学计数法
% % ylim([600 620])
% 
% subplot(2,3,5)
% y11(:,5)=pi*y(:,5).^2*1e12;
% n=5;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t./60,pi*y(:,5).^2*1e12,'r',LineWidth=3);
% % plot(t1./60,pi*y1(:,5).^2*1e12, 'b',LineWidth=3);
% hold on;
% ylabel('$A_a(\mu m^2)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% xlim([0 tend./60]);
% xticks(0:tend/60/4:tend/60)
% ax = gca;
% ax.YAxis.Exponent = 2; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% % ylim([0 2000])
% 
% 
% subplot(2,3,6)
% y11(:,6)=y(:,6);
% n=6;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t./60,y(:,6),'r',LineWidth=3);hold on;
% % plot(t1./60,y1(:,6), 'b',LineWidth=3);
% hold on;
% % xticks(0:10:tend)
% ylabel('$\theta_0 (rad)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% set(gca,'fontsize',23,'linewidth',3,'fontname','Arials');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% ax = gca;
% ax.YAxis.Exponent = -1; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% 
% figure
% seff=area_eff(y(:,5),y(:,6));
% s_all=seff+pi.*y(:,5).^2;
% tension=M_tension(s_all,tension_cortex,y(:,4));
% delta_p=2.*tension.*sin(y(:,6))./y(:,5);
% pi_in=y(:,2)*R*T./y(:,1);
% delta_pi=pi_in-pi_out;
% v_ex=velocity_ex(k_ex(i),y(:,3));
% v_en=velocity_en(k_en(j),tension,a,b);
% Gamma1=Gamma(y(:,7),k_1);
% l=Length(y(:,7),k_1);
% l1=10e-9;
% f=k_1*(l-l1);
% v_roulr=(k_on(l).*(5e16-y(:,7))-k_off(f).*y(:,7));
% 
% 
% subplot(2,3,1)
% y11(:,7)=Gamma1;
% n=7;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t/60,y11(:,7), 'r',LineWidth=3);hold on;
% % plot(t1/60,y1(:,2)*R*T./y1(:,1)-0.5e6*ones(size(t1,1),1), 'b',LineWidth=3);
% set(gca,'fontsize',20,'linewidth',2,'fontname','Arials');
% ylabel('$\Delta\Pi_{out} (pa)$','FontSize',10,'Interpreter','latex');
% ylabel('$\Gamma (J m^-2)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% ax.YAxis.Exponent = -4; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% 
% % A_c=1E12.*pi*y(:,5).^2;
% subplot(2,3,2)
% y11(:,8)=tension;
% n=8;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t./60,tension, 'r',LineWidth=3);
% hold on;
% set(gca,'fontsize',20,'linewidth',2,'fontname','Arials');
% ylabel('$Tension (N/m)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% ax.YAxis.Exponent = -4; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% subplot(2,3,3)
% y11(:,9)=s_all*1e12;
% n=9;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t/60,y11(:,9), 'r',LineWidth=3);hold on;
% % plot(t1/60,(area_eff(y1(:,5),y1(:,6))+pi*y1(:,5).^2)*1e12, 'b',LineWidth=3);hold on;
% ylabel('$S_{eff}(\mu m^2)$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% yline(s1*1e12, 'g',LineWidth=3,LineStyle='--');hold on
% yline(s2*1e12, 'g',LineWidth=3,LineStyle='--');hold on
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% ax.YAxis.Exponent = 3; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% subplot(2,3,4)
% y11(:,10)=1e18*J_water(alpha,seff,pi_in,pi_out,r_vesicle,delta_p,v_ex,v_en);
% n=10;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% % plot(t/60,y11(:,10), 'r',LineWidth=3);hold on;
% % plot(t/60,1e18*4*pi.*(-v_ex+v_en)*r_vesicle^3/3, 'g',LineWidth=3);hold on;
% yyaxis left
% plot(t/60,-alpha.*(-delta_pi).*seff*1e18, 'r',LineWidth=3);hold on;
% ylim([min(-alpha.*(-delta_pi).*seff*1e18) max((-alpha.*(-delta_pi).*seff*1e18))]);
% ylabel('$J_{water-\Delta \Pi}(\mu m^3 s^{-1})$','FontSize',10,'Interpreter','latex');
% yyaxis right
% plot(t/60,-alpha.*(delta_p).*seff*1e18, 'b',LineWidth=3);hold on;
% ylim([min(-alpha.*(delta_p).*seff*1e18) max((-alpha.*(delta_p).*seff*1e18))]);
% % plot(t(1:end-1)/60,1e18*diff(y(:,1))./diff(t), 'b',LineWidth=3);hold on; 
% ylabel('$J_{water-\Delta P}(\mu m^3 s^{-1})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% % ax.YAxis.Exponent = 3; %常数-3为指数值，改为0即不使用科学计数法
% % ylim([50*y_min 20*max(y11(:,n))]);
% 
% 
% subplot(2,3,5)
% y11(:,11)=v_en;
% n=11;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t/60,y11(:,11), 'r',LineWidth=3);hold on;
% % plot(t1/60,(area_eff(y1(:,5),y1(:,6))+pi*y1(:,5).^2)*1e12, 'b',LineWidth=3);hold on;
% ylabel('$k_{endocytosis}(s^{-1})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% % ax = gca;
% % ax.YAxis.Exponent = 3; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% 
% subplot(2,3,6)
% y11(:,12)=y(:,7);
% n=12;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% plot(t/60,y11(:,n), 'r',LineWidth=3);hold on;
% % plot(t1/60,(area_eff(y1(:,5),y1(:,6))+pi*y1(:,5).^2)*1e12, 'b',LineWidth=3);hold on;
% ylabel('$\rho_{lr}(s^{-1})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% % ax.YAxis.Exponent = 3; %常数-3为指数值，改为0即不使用科学计数法
% ylim([y_min 1.1*max(y11(:,n))]);
% 
% 
% 
% figure
% plot(t/60,v_roulr, 'r',LineWidth=3);hold on;
% % plot(t1/60,(area_eff(y1(:,5),y1(:,6))+pi*y1(:,5).^2)*1e12, 'b',LineWidth=3);hold on;
% ylabel('$V_{\rho lr}(s^{-1})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% % ax.YAxis.Exponent = 3; %常数-3为指数值，改为0即不使用科学计数法
% 
% figure
% subplot(1,2,1)
% y11(:,10)=1e18*J_water(alpha,seff,pi_in,pi_out,r_vesicle,delta_p,v_ex,v_en);
% n=10;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% % plot(t/60,y11(:,10), 'r',LineWidth=3);hold on;
% % plot(t/60,1e18*4*pi.*(-v_ex+v_en)*r_vesicle^3/3, 'g',LineWidth=3);hold on;
% yyaxis left
% plot(t/60,-alpha.*(-delta_pi).*seff*1e18, 'r',LineWidth=3);hold on;
% ylim([min(-alpha.*(-delta_pi).*seff*1e18) max((-alpha.*(-delta_pi).*seff*1e18))]);
% yyaxis right
% plot(t/60,-alpha.*(delta_p).*seff*1e18, 'b',LineWidth=3);hold on;
% ylim([min(-alpha.*(delta_p).*seff*1e18) max((-alpha.*(delta_p).*seff*1e18))]);
% % plot(t(1:end-1)/60,1e18*diff(y(:,1))./diff(t), 'b',LineWidth=3);hold on; 
% ylabel('$J_{water}(\mu m^3 s^{-1})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;
% 
% subplot(1,2,2)
% y11(:,10)=1e18*J_water(alpha,seff,pi_in,pi_out,r_vesicle,delta_p,v_ex,v_en);
% n=10;
% y_min=min(y11(:,n))-0.1*(max(y11(:,n))-min(y11(:,n)));
% v = [t(I)./60 y_min; t(I)./60  1.1*max(y11(:,n)); max(t)./60 1.1*max(y11(:,n)); max(t)./60 y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','green','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% v = [t(II)./60 y_min; t(II)./60  1.1*max(y11(:,n)); t(I)./60 1.1*max(y11(:,n)); t(I)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','blue','FaceAlpha',.15);
% set(fill3,{'LineStyle'},{'none'});
% v = [0 y_min; 0  1.1*max(y11(:,n)); t(II)./60 1.1*max(y11(:,n)); t(II)./60  y_min];
% f = [1 2 3 4];
% fill3=patch('Faces',f,'Vertices',v,'FaceColor','red','FaceAlpha',.2);
% set(fill3,{'LineStyle'},{'none'});
% hold on
% box on;
% % plot(t/60,y11(:,10), 'r',LineWidth=3);hold on;
% % plot(t/60,1e18*4*pi.*(-v_ex+v_en)*r_vesicle^3/3, 'g',LineWidth=3);hold on;
% plot(t(1:end-1)/60,1e18*diff(y(:,1))./diff(t), 'b',LineWidth=3);hold on; 
% ylabel('$J_{water}(\mu m^3 s^{-1})$','FontSize',10,'Interpreter','latex');
% xlabel('$t(min)$','FontSize',10,'Interpreter','latex');
% xlim([0 tend/60]);
% xticks(0:tend/60/4:tend/60)
% set(gca,'fontsize',25,'linewidth',3,'fontname','Arials');
% set(gca,'XTickLabelRotation',0)
% ax = gca;