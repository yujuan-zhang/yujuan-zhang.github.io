"""Synthetic linear-model demonstration, not RNA-seq differential analysis."""
import json
import numpy as np
condition=np.array([0,0,0,1,1,1])
batch=condition.copy()
X=np.column_stack([np.ones(6),batch,condition])
y=np.array([3.,4.,5.,7.,8.,9.])
beta=np.linalg.lstsq(X,y,rcond=None)[0]
v=np.array([0.,1.,-1.])
np.testing.assert_allclose(X@v,np.zeros(6))
pure_batch=np.array([4.,4.,0.])
pure_condition=np.array([4.,0.,4.])
np.testing.assert_allclose(X@pure_batch,X@pure_condition)
np.testing.assert_allclose(X@beta,X@pure_condition)
assert np.linalg.matrix_rank(X)==2
balanced_condition=np.array([0,0,1,1,0,0,1,1])
balanced_batch=np.array([0,0,0,0,1,1,1,1])
Z=np.column_stack([np.ones(8),balanced_batch,balanced_condition])
assert np.linalg.matrix_rank(Z)==3
if __name__=='__main__':
 print(json.dumps({'confounded_design':X.astype(int).tolist(),
 'confounded_rank':int(np.linalg.matrix_rank(X)), 'columns':3,
 'least_squares_coefficients':beta.tolist(),
 'pure_batch_coefficients':pure_batch.tolist(),
 'pure_condition_coefficients':pure_condition.tolist(),
 'same_fitted_values':(X@pure_batch).tolist(),
 'balanced_rank':int(np.linalg.matrix_rank(Z)),
 'numpy_version':np.__version__, 'status':'All synthetic checks passed'},indent=2))
