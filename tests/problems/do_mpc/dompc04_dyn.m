function dx = dompc04_dyn(x, u)
% x = [water; monomer; product (kg); temperatures of the reactor, its wall, jacket, heat exchanger and coolant (K); monomer fed so far; temperature if cooling failed]
% u = [feed (kg/h); temperatures of the water into the jacket and the heat exchanger]
% Equations and names as in do-mpc's template_model.py
    R         = 8.314;
    T_F       = 25 + 273.15;
    E_a       = 8500.0;
    delH_R    = 950.0;
    A_tank    = 65.0;
    k_0       = 7.0;
    k_U2      = 32.0;
    k_U1      = 4.0;
    w_WF      = .333;
    w_AF      = .667;
    m_M_KW    = 5000.0;
    fm_M_KW   = 300000.0;
    m_AWT_KW  = 1000.0;
    fm_AWT_KW = 100000.0;
    m_AWT     = 200.0;
    fm_AWT    = 20000.0;
    m_S       = 39000.0;
    c_pW      = 4.2;
    c_pS      = .47;
    c_pF      = 3.0;
    c_pR      = 5.0;
    k_WS      = 17280.0;
    k_AS      = 3600.0;
    k_PS      = 360.0;
    alfa      = 5*20e4*3.6;
    p_1       = 1.0;

    m_W = x(1);  m_A = x(2);  m_P = x(3);
    T_R = x(4);  T_S = x(5);  Tout_M = x(6);  T_EK = x(7);  Tout_AWT = x(8);
    m_dot_f = u(1);  T_in_M = u(2);  T_in_EK = u(3);

    U_m   = m_P / (m_A + m_P);
    m_ges = m_W + m_A + m_P;
    k_R1  = k_0 * exp(-E_a/(R*T_R)) * ((k_U1 * (1 - U_m)) + (k_U2 * U_m));
    k_R2  = k_0 * exp(-E_a/(R*T_EK)) * ((k_U1 * (1 - U_m)) + (k_U2 * U_m));
    k_K   = ((m_W / m_ges) * k_WS) + ((m_A/m_ges) * k_AS) + ((m_P/m_ges) * k_PS);

    dot_m_W = m_dot_f * w_WF;
    dot_m_A = (m_dot_f * w_AF) - (k_R1 * (m_A-((m_A*m_AWT)/(m_W+m_A+m_P)))) - (p_1 * k_R2 * (m_A/m_ges) * m_AWT);
    dot_m_P = (k_R1 * (m_A-((m_A*m_AWT)/(m_W+m_A+m_P)))) + (p_1 * k_R2 * (m_A/m_ges) * m_AWT);
    dot_T_R = 1/(c_pR * m_ges) * ((m_dot_f * c_pF * (T_F - T_R)) - (k_K*A_tank * (T_R - T_S)) - (fm_AWT * c_pR * (T_R - T_EK)) + (delH_R * k_R1 * (m_A-((m_A*m_AWT)/(m_W+m_A+m_P)))));
    dx = [dot_m_W
          dot_m_A
          dot_m_P
          dot_T_R
          1/(c_pS * m_S) * ((k_K*A_tank * (T_R - T_S)) - (k_K*A_tank * (T_S - Tout_M)))
          1/(c_pW * m_M_KW) * ((fm_M_KW * c_pW * (T_in_M - Tout_M)) + (k_K*A_tank * (T_S - Tout_M)))
          1/(c_pR * m_AWT) * ((fm_AWT * c_pR * (T_R - T_EK)) - (alfa * (T_EK - Tout_AWT)) + (p_1 * k_R2 * (m_A/m_ges) * m_AWT * delH_R))
          1/(c_pW * m_AWT_KW) * ((fm_AWT_KW * c_pW * (T_in_EK - Tout_AWT)) - (alfa * (Tout_AWT - T_EK)))
          m_dot_f
          delH_R/(m_ges*c_pR)*dot_m_A - (dot_m_A+dot_m_W+dot_m_P)*(m_A*delH_R/(m_ges*m_ges*c_pR)) + dot_T_R];
end
