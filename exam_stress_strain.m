s=10e-6:30e-6/100000:40e-6;
s_ref=10e-6*ones(1,size(s,2));
sc=15e-6;
% f1=M_tension(s,sc,k,tension_cortex,s_ref);
for i=1:size(s,2)
if s(i)<sc
    f1(i)=k/2.*(s(i)-s_ref(i))./s_ref(i)-tension_cortex;
elseif s(i)<2*sc
    f1(i)=k/2.*(sc-s_ref(i))./s_ref(i)-tension_cortex;
else
    f1(i)=k/2.*(sc-s_ref(i))./s_ref(i)-tension_cortex+ k/2.*(exp(1*(s(i)-2*sc)./s_ref(i))-1);
end
i=i+1;
end
f2=k/2*(s./s_ref-1)-tension_cortex;
plot(s*1e6,f1, 'r',LineWidth=3);hold on;
plot(s(1:10000:end)*1e6,f2(1:10000:end),'--o',Color='g',LineWidth=2);
xline(sc*1e6,LineStyle="--",LineWidth=3,Color='b');
xline(2*sc*1e6,LineStyle="--",LineWidth=3,Color='b');
xticks(10:10:40)
ylabel('$Teansion(N/m)$','FontSize',28,'Interpreter','latex');
xlabel('$S(\mu {m}^2)$','FontSize',28,'Interpreter','latex');
set(gca,'linewidth',1.5,'fontsize',18,'fontname','Arials');