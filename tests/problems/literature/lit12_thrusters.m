function [alpha, T_min, T_max] = lit12_thrusters()
% Fuel use per unit of net thrust (s/m), and the limits on the net thrust (N): six thrusters of 3.1 kN, at 30-80%, canted at 27 deg
    n = 6;  T = 3100;  I_sp = 225;  g_e = 9.807;  phi = 27;
    alpha = 1 / (I_sp * g_e * cosd(phi));
    T_min = n * 0.3*T * cosd(phi);
    T_max = n * 0.8*T * cosd(phi);
end
