function dydt=function_spread(~,y,sc,pi_out,i,j,miu,ES)

global k tension_cortex a b k_ex k_en R T sc alpha beta gamma TC TS pi_c r_vesicle Gamma0  eita s1 s2;

l1=10e-9;%弹簧静长用于f

%主函数体
dydt=zeros(7,1);

seff=area_eff(y(5),y(6));
s_all=seff+pi*y(5)^2;
% tension=k/2*((s_all)/y(4)-1)-tension_cortex;
tension=M_tension(s_all,tension_cortex,y(4));
delta_p=2*tension*sin(y(6))/y(5);
pi_in=y(2)*R*T/y(1);
delta_pi=pi_in-pi_out;
v_ex=velocity_ex(k_ex(i),y(3));
v_en=velocity_en(k_en(j),tension,a,b);
k11=k1(miu,ES);
l=Length(y(7),k11);%等效弹簧拉伸长度
f=k11*(l-l1);


j1=J1(tension,TS,TC,beta,delta_pi);
j2=J2(gamma,pi_c,delta_pi);
j3=J3(seff,pi_in,pi_out,v_ex,v_en,r_vesicle);

dydt(1)=J_water(alpha,seff,pi_in,pi_out,r_vesicle,delta_p,v_ex,v_en);% y1=volume
dydt(2)=seff*(j1+j2+j3);% y2=number of ions
dydt(3)=-v_ex+v_en; % y3=number of vesicles
dydt(4)=4*pi*r_vesicle^2*(v_ex-v_en);% y4=S_ref
dydt(5)=y(1)/volume(y(5),y(6))-1;%r0
dydt(6)=Gamma(y(7),k11)/tension/(1-cos(y(6)))-1;%sita0
dydt(7)=(k_on(l)*(50e16*600-y(7))-k_off(f)*y(7));%配体-受体键面密度ρlr

if s1<=s_all&&s_all<=s2
    dydt(3)=0;
    dydt(4)=0;
end

end