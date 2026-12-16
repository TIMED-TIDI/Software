"""Small source-order Numerical Recipes LU kernels for calibration regression."""
import numpy as np

def lu_factor(matrix):
    a=np.array(matrix,'f8',copy=True); n=len(a)
    if a.shape!=(n,n) or not np.all(np.isfinite(a)): raise ValueError('Invalid LU matrix')
    maxima=np.max(abs(a),axis=1)
    if np.any(maxima==0): raise np.linalg.LinAlgError('Source LU: zero row')
    scale=1/maxima; pivots=np.zeros(n,int)
    for j in range(n):
        for i in range(j):
            value=a[i,j]
            for k in range(i): value-=a[i,k]*a[k,j]
            a[i,j]=value
        maximum=0.; pivot=j
        for i in range(j,n):
            value=a[i,j]
            for k in range(j): value-=a[i,k]*a[k,j]
            a[i,j]=value; score=scale[i]*abs(value)
            if score>=maximum: maximum=score; pivot=i
        if j!=pivot: a[[j,pivot]]=a[[pivot,j]]; scale[pivot]=scale[j]
        pivots[j]=pivot
        if a[j,j]==0: a[j,j]=1e-20
        if j!=n-1:
            reciprocal=1/a[j,j]
            for i in range(j+1,n): a[i,j]*=reciprocal
    return a,pivots

def lu_solve(factor,pivots,vector):
    b=np.array(vector,'f8',copy=True); n=len(b); first=None
    for i in range(n):
        pivot=pivots[i]; value=b[pivot]; b[pivot]=b[i]
        if first is not None:
            for j in range(first,i): value-=factor[i,j]*b[j]
        elif value!=0: first=i
        b[i]=value
    for i in range(n-1,-1,-1):
        value=b[i]
        for j in range(i+1,n): value-=factor[i,j]*b[j]
        if factor[i,i]!=0: b[i]=value/factor[i,i]
    return b

def source_solve(matrix,vector,refine=False):
    factor,pivots=lu_factor(matrix); result=lu_solve(factor,pivots,vector)
    if refine:
        residual=-np.array(vector,'f8',copy=True)
        for i in range(len(result)):
            for j in range(len(result)): residual[i]+=matrix[i,j]*result[j]
        result-=lu_solve(factor,pivots,residual)
    return result

def source_inverse(matrix):
    factor,pivots=lu_factor(matrix); eye=np.eye(len(matrix))
    return np.column_stack([lu_solve(factor,pivots,column) for column in eye.T])
