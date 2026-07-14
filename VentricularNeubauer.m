function xdot = VentricularNeubauer(t, x, DIM, p)

  xdot=zeros(DIM,1);

  theta_a = p.theta_0 + x(0+5);

  a_1 = p.a_01 + p.length * 2 * x(1);
  a_2 = p.a_02 + p.length * 2 * x(3);
  a_vm = a_2-p.length*2*tan(theta_a)*p.d_03*cos(theta_a);
  a_4 = p.a_04 + p.length * 2 * x(7);
  a_5 = p.a_05 + p.length * 2 * x(9);
  a_vent = p.a_vent;
  d_3 = p.d_03;

  a_min = min(a_1, a_2);
  a_min = min(a_min, a_vm);
  a_min = min(a_min, a_4);
  a_min = min(a_min, a_5);    

  if a_min>0
    P_1 = p.P_s*(1.0-(a_min*Theta(a_min)/a_1)^(2.0))*Theta(a_1);
    P_2 = p.P_s*(1.0-(a_min*Theta(a_min)/a_2)^(2.0)) ...
        *Theta(a_1)*Theta(a_2)*Theta(a_1-a_vm)*Theta(a_2-a_vm);
    P_vent = p.P_s*(1.0-Theta(a_min)*(a_min/a_vent)^2.0);
    P_4 = p.P_s*(1.0-Theta(a_min)*(a_min/a_4)^2);    
    P_5 = 0.0;
    if a_min==a_1
      P_1=0; P_2=0; P_vm=0; P_vent=0; P_4=0; 
    end
    if a_min==a_2
      P_2=0; P_vm=0; P_vent=0; P_4=0; 
    end
    if a_min==a_vm
      P_vm=1; P_vent=0; P_4=0; 
    end
    if a_min==a_4
      P_vm=1; P_4=0;       
    end
    if a_min==a_5
      P_vm=1; 
    end
  else
    if     a_1<0
      P_1=0; P_2=0; P_vm=0; P_vent=0; P_4=0; P_5=0; 
    elseif a_2<0 
      P_1=p.P_s; P_2=0; P_vm=0; P_vent=0; P_4=0; P_5=0; 
    elseif a_vm<0
      P_1=p.P_s; P_2=p.P_s; P_vm=2; P_vent=0; P_4=0; P_5=0;
    elseif a_4<0
      P_1=p.P_s; P_2=p.P_s; P_vm=3; P_vent=p.P_s; P_4=0; P_5=0;      
    elseif a_5<0
      P_1=p.P_s; P_2=p.P_s; P_vm=3; P_vent=p.P_s; P_4=p.P_s; P_5=0;            
    end
  end
  
  if     P_vm==0
    Integrated_P = 0;
    Integrated_yP = 0;
  elseif P_vm==1
    Integrated_P = p.P_s*d_3*cos(theta_a)* ...
      (1.0-((a_min*Theta(a_min))^(2.0)/(a_vm*a_2)))* ...
      Theta(a_1)*Theta(a_2)*Theta(a_1-a_vm)*Theta(a_2-a_vm);
    Integrated_yP = a_2*Integrated_P/(p.length*2*tan(theta_a)) + ...
      (p.P_s/(p.length*(2*tan(theta_a)))^(2.0))* ...
      (0.5*((a_vm)^(2.0)-(a_2)^(2.0))-(a_min*Theta(a_min))^(2.0)*log(abs(a_vm/a_2)))* ...
      Theta(a_1)*Theta(a_2)*Theta(a_1-a_vm)*Theta(a_2-a_vm);
  elseif P_vm==2
    Integrated_P = p.P_s*a_2/(2.0*p.length*tan(theta_a));
    Integrated_yP = 0.5*p.P_s*(a_2/(2.0*p.length*tan(theta_a)))^2;
  elseif P_vm==3
    Integrated_P = p.P_s*d_3*cos(theta_a);
    Integrated_yP = 0.5*p.P_s*(d_3*cos(theta_a))^2;
  end

  if a_vm<0
    Integrated_P_vent = P_vent*a_2/(2.0*p.length*tan(theta_a));
    Integrated_yP_vent = 0.5*P_vent*(a_2/(2.0*p.length*tan(theta_a)))^2;
  else
    Integrated_P_vent = P_vent*d_3*cos(theta_a);
    Integrated_yP_vent = 0.5*P_vent*(d_3*cos(theta_a))^2;
  end

  
  F_1   = p.length * p.d_1 * P_1;
  F_2   = p.length * p.d_2 * P_2 + p.length * (Integrated_P-Integrated_P_vent);
  F_3 = - p.length * (cos(theta_a))^(-2.0) * (Integrated_yP-Integrated_yP_vent);

  xdot(1) = x(2);
  xdot(2) = (1.0/p.m_1)*( ...
    - p.r_1*x(2) - p.k_1*x(1) ...
    - p.k_c*(x(1)-x(3)) ...
    + (p.c_1*abs(a_1)/(2*p.length))*Theta(-1.0*a_1) ...
    + F_1);
  xdot(3) = x(4);
  xdot(5) = x(6);

  eta = 1.0;
  eta = 3.0;
  mat00 = p.m_2+p.m_3;
  mat01 = -0.5*p.m_3*d_3*cos(theta_a);
  mat10 = -0.5*p.m_3*d_3*cos(theta_a);
  mat11 =  p.m_3*(d_3)^(2.0)/3.0;
  vec0  = -p.r_2*x(4) - p.k_2*x(3) ...
         - p.k_c*(x(3)-x(1)) ...
         - 0.5*p.m_3*d_3*(x(6))^(2.0)*sin(theta_a) ...
         + (p.c_2*abs(a_2)/(2*p.length))*Theta(-1.0*a_2) ...
         + F_2;
  vec1 = -p.r_3*x(6)-p.k_3*(x(5)+eta*(x(5))^(3.0))+F_3;

  det = mat00 * mat11 - mat01 * mat10;
  xdot(4) = (  mat11 * vec0 - mat01 * vec1) / det;
  xdot(6) = (- mat10 * vec0 + mat00 * vec1) / det;

  xdot(7) = x(7+1);
  xdot(7+1) = (1.0/p.m_4)*( ...
    - p.r_4*x(7+1) - p.k_4*x(7+0) ...
    - p.k_c45*(x(7+0)-x(7+2)) ...
    + (p.c_4*abs(a_4)/(2*p.length))*Theta(-1.0*a_4) ...			      
    + P_4*p.length*p.d_4);

  xdot(7+2) = x(7+3);
  xdot(7+3) = (1.0/p.m_5)*( ...
    - p.r_5*x(7+3) - p.k_5*x(7+2) ...
    - p.k_c45*(x(7+2)-x(7+0)) ...
    + (p.c_5*abs(a_5)/(2*p.length))*Theta(-1.0*a_5) ...			      
    + P_5*p.length*p.d_5);

end
