function y=J_water(alpha,seff,pi_in,pi_out,r_vesicle,delta_p,v_ex,v_en)
delta_pi=pi_in-pi_out;
y=-alpha.*(delta_p-delta_pi).*seff+4*pi.*(-v_ex+v_en)*r_vesicle^3/3;
end