function XW = winsor(X,p)

q_L = quantile(X(:),p);
q_U = quantile(X(:),1-p);

XW = X;

XW(X <= q_L) = q_L;
XW(X >= q_U) = q_U;


