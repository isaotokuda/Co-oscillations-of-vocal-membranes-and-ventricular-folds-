function p = GetStandardParameters(Q_parameter_vf,adduction)

  p.P_s = 0.00800;

  p.theta_0 = (1.8/180.0)*pi;     %Mergel 1.8 degrees
  p.a_01 = adduction;
  p.a_02 = 1.0*0.05;
  p.d_1  = 0.25;
  p.d_2  = 0.05;
  p.d_03 = 0.05; 

  %% Standard Parameter Set
  p.m_1 = 0.125/Q_parameter_vf;
  p.m_2 = 0.025/Q_parameter_vf;
  q_m   = 10.00;         %Neubauer
  p.m_3 = p.m_2/q_m; %Neubauer

  p.k_1 = Q_parameter_vf*0.080;
  p.k_2 = Q_parameter_vf*0.008;
  p.k_c = Q_parameter_vf*0.025;

  f_3 = 0.250;
  p.k_3 = (1.0/3.0)*p.m_3*p.d_03*p.d_03*(2.0*pi*f_3)^(2.0); 

  p.c_1 = 3.0*p.k_1;
  p.c_2 = 3.0*p.k_2;
  p.c_3 = 0.0*p.k_3;

  p.rho = 0.00113;
  %% length of folds in cm  (Standard Ishizaka-Flanagan: 1.4) */
  p.length = 1.400;

  %% DampingParameters
  p.r_1 = 0.02;
  p.r_2 = 0.02;

  dampingratio = 0.1;    
  critical = 2.0*sqrt((1.0/3.0)*p.k_3*p.m_3*(p.d_03)^(2.0));
  p.r_3 = dampingratio*critical;

  p.d_4  = 0.25;
  p.d_5  = 0.05;
  p.a_04 = 2.00*0.05;
  p.a_05 = 2.00*0.05;
  p.a_04 = 0.50*0.05;
  p.a_05 = 0.50*0.05;
  p.a_04 = 1.00*0.05;
  p.a_05 = 1.00*0.05;
  p.a_vent = 20.0*0.05;
  p.m_4 = 0.125;
  p.m_5 = 0.025;
  p.k_4 = 0.080;
  p.k_5 = 0.008;
  p.k_c45 = 0.025;  
  p.c_4 = 3.0*p.k_4;
  p.c_5 = 3.0*p.k_5;
  p.r_4 = 0.02;
  p.r_5 = 0.02;
  
end
