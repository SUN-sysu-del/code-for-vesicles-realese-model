function y =J1(x,TS,TC,beta,delta_pi)
    % 定义力敏感通道的开启boltzmann函数(logistic_function)
    x0=(TS+TC)/2;
    L=-beta.*(TS-TC).*delta_pi;
    dx=(TS-TC)/8;
    y=L.*(1-1./(1+exp((x-x0)./dx)));

  
%         y1 = 0; 
%  
%         y2 = -beta*(x-TC)*delta_pi;
% 
%         y3 = -beta*(TS-TC)*delta_pi;
%  
% %   
%   y=y1.*(x<TC)+y2.*(x>=TC & x<TS)+y3.*(x>=TS);

end