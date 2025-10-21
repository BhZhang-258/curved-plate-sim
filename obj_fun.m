function [energy, grad , hessian] = obj_fun(mesh, x, rest_state,unconsInd, is_proj,ojb_flag)

[eEnergy, grad_E , hessian_E] = elasticEnergy_singlelayer(mesh, x, rest_state, is_proj,ojb_flag);

[gEnergy, grad_g , ~] = getFpress(mesh, x, rest_state);

energy = eEnergy + gEnergy;

grad  = grad_E(unconsInd) + grad_g(unconsInd);

hessian = hessian_E(unconsInd,unconsInd) ;




end







