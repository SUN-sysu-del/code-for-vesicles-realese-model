function y=J3(seff,pi_in,pi_out,v_ex,v_en,r_vesicle)
R=8.314;T=300;
y=1./seff.*4.*pi.*r_vesicle.^3/(3.*R.*T)*(-pi_in.*v_ex+pi_out.*v_en);
end