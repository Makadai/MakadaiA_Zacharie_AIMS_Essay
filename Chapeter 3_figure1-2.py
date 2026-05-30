#!/usr/bin/env python
# coding: utf-8

# # Figure 3.1

# ## Setting of all parameters and define the private parity check matrix

# In[14]:


m = 5
t = 4

# -------------------------------------------------
# Base field
# -------------------------------------------------
F2 = GF(2)
R.<x> = PolynomialRing(F2)

# irreducible polynomial
f = x^5 + x^3 + 1

# extension field GF(2^5)
K.<a> = GF(2^m, modulus=f)

# support
L = list(K)

# -------------------------------------------------
# Goppa polynomial
# -------------------------------------------------
S.<y> = PolynomialRing(K)

g = y^4 + y + 1

# -------------------------------------------------
# Build parity-check matrix H
# -------------------------------------------------
n = len(L)

H = Matrix(K, 2*t, n)

for j in range(n):

    alpha = L[j]

    g_alpha = g(alpha)

    # avoid division by zero
    val = K(0) if g_alpha == 0 else g_alpha^(-2)

    power = K(1)

    for i in range(2*t):

        H[i, j] = power * val

        power *= alpha

# -------------------------------------------------
# Display H
# -------------------------------------------------
#H


# ## hamming_weight_matrices

# In[15]:


# -----------------------------
# Hamming weight function
# -----------------------------
def hamming_weight_matrices(H, m):

    def wt(x):
        return x.integer_representation().bit_count()

    HW = Matrix(ZZ, H.nrows(), H.ncols())

    for i in range(H.nrows()):
        for j in range(H.ncols()):
            HW[i, j] = wt(H[i, j])

    return HW


# -----------------------------
# Example usage (assumes H_list already exists)
# -----------------------------
H_wt = hamming_weight_matrices(H, m)
#H_wt


# ## Function of Precomputation 

# In[9]:


def wt(x, m,):
    # Get integer representation of the field element
    val = x.integer_representation()
    # Convert to binary string of length m
    bin_str = bin(val)[2:].zfill(m)
    # Count number of '1's
    return bin_str.count('1')
def precomputation(L,m,t):
    precomp = {}
    for alpha in L:
        for beta in L:
            weight_list = []
            for i in range(2*t):
                val = alpha^i * beta
                weight_list.append(wt(val,m))
            precomp[tuple(weight_list)] = (alpha, beta)
    return precomp
precomp=precomputation(L,m,t)
#precomp


# ## Exhausitive attack function

# In[10]:


def Recover_pairs(H_wt,L,m,t):
    H_F2_T = list(map(list, zip(*H_wt)))
    recovered_pairs = {}
    precomp = precomputation(L,m,t)
    i = 0
    for trace in H_F2_T :
        key = tuple(trace)
        if key in precomp:
            alpha, beta = precomp[key]

            g_inv2 = beta

            if g_inv2 == 0:
                continue

            g_sq = g_inv2^-1
            g_alpha = g_sq^(2^(m-1))

            recovered_pairs[i] = (alpha, g_alpha)
            i += 1
    return recovered_pairs
recov_list=Recover_pairs(H_wt,L,m,t)
#recov_list


# In[13]:


from collections import Counter

# Your dictionary
# Extract the first value from each tuple
first_values = [v[0] for v in recov_list.values()]

# Count occurrences
counts = Counter(first_values)

# Display results
for value, count in counts.items():
    print(f"{value} : {count}")


# ## Add noise in the sequence of Hamming weight and evoluation of the discovery number

# In[5]:


from collections import Counter
import random


# -------------------------------------------------
# Count unique recovered alpha values
# -------------------------------------------------
def count_good_pairs(d):

    first = [v[0] for v in d.values()]

    c = Counter(first)

    return sum(1 for x in first if c[x] == 1)


# -------------------------------------------------
# Recovery experiment with noise
# -------------------------------------------------
def number_of_recovering(a, H_wt, L, m, t):

    noisy = []

    # add noise
    for row in H_wt:

        new_row = []

        for x in row:

            y = x

            if random.random() < (1 - a):
                y = x + random.choice([1, -1])

            new_row.append(y)

        noisy.append(new_row)

    # recover pairs
    pairs = Recover_pairs(noisy, L, m, t)

    # recovery probability
    pe = count_good_pairs(pairs) * 1.0 / (m * t)

    if pe > 1:
        pe = 1

    return a, pe
a = 1     #the accuracy of classifier

number_of_recovering(a, H_wt, L, m, t)


# ## Running the attack 100 times with accuracy in interval [0.65,1]

# In[6]:


import numpy as np
a=np.linspace(0.65,1,100)
N=[]
for i in a:
    n=number_of_recovering(i,H_wt,L,m,t)
    N.append(n)
#N


# ## Plottingof figure 3.1 resuming the attack success in function of accuracy

# In[7]:


import matplotlib.pyplot as plt

def figure_3_1(N):
    xs = [d[0] for d in N]
    ys = [d[1] for d in N]  
    plt.figure()
    plt.plot(xs, ys,'.', label=f" with  {f}")    
    plt.xlabel("accuracy of classifier")
    plt.ylabel("attack success")
    plt.legend()
    plt.grid(True)
    plt.savefig(f"Maksuniqplot1.{f}.png", dpi=300)
    plt.show()


# call
Fig=figure_3_1(N)


# In[ ]:





# # Figure 3.2

# ## Create a matrix for decapsulation

# In[16]:


m=5
t=4
def build_H_matrices(data, m, t, g=None):

    all_H = []

    for (K, a, f, L) in data:

        # IMPORTANT: polynomial ring must be rebuilt per field
        R.<x> = PolynomialRing(K)

        # build g inside SAME ring context
        if g is None:
            g_K = x^4 + x + 1
        else:
            g_K = R(g)   # re-interpret g in current ring

        n = len(L)
        H = Matrix(K, 2*t, n)

        for j in range(n):

            alpha = L[j]   # already in K, NO coercion

            g_alpha = g_K(alpha)

            val = K(0) if g_alpha == 0 else g_alpha^-2

            powers = [K(1)]
            for i in range(1, 2*t):
                powers.append(powers[-1] * alpha)

            for i in range(2*t):
                H[i, j] = powers[i] * val

        all_H.append(H)

    return all_H


# -----------------------
# build data correctly
# -----------------------
F2 = GF(2)
R0.<x> = PolynomialRing(F2)
polys = []
for i in range(2^m):
    coeffs = [(i >> j) & 1 for j in range(m)]
    f = x^m + sum(coeffs[j]*x^j for j in range(m))
    if f.is_irreducible():
        polys.append(f)


data = []
L_list=[]
for f in polys:
    K.<a> = GF(2^m, modulus=f)
    L = list(K)
    data.append((K, a, f, L))
    L_list.append(L)

# -----------------------
# run
# -----------------------
H_list = build_H_matrices(data, m, t)
#H_list


# ## Calculate a hamming weight function

# In[17]:


# -----------------------------
# Hamming weight function
# -----------------------------
def hamming_weight_matrices(H_list, m):

    def wt(x):
        return x.integer_representation().bit_count()

    HW_list = []

    for H in H_list:

        HW = Matrix(ZZ, H.nrows(), H.ncols())

        for i in range(H.nrows()):
            for j in range(H.ncols()):
                HW[i, j] = wt(H[i, j])

        HW_list.append(HW)

    return HW_list


# -----------------------------
# Example usage (assumes H_list already exists)
# -----------------------------
H_wt_list = hamming_weight_matrices(H_list, m)

# display results
for k, HW in enumerate(H_wt_list):
    print(f"\nHamming weight matrix {k}:")
    print(HW)


# ## Precomputation

# In[18]:


def wt(x, m,):
    # Get integer representation of the field element
    val = x.integer_representation()
    # Convert to binary string of length m
    bin_str = bin(val)[2:].zfill(m)
    # Count number of '1's
    return bin_str.count('1')
def precomputation(L_list,m,t):
    precomp_list=[]
    for L in L_list:
        precomp = {}
        for alpha in L:
            for beta in L:
                weight_list = []
                for i in range(2*t):
                    val = alpha^i * beta
                    weight_list.append(wt(val,m))
                precomp[tuple(weight_list)] = (alpha, beta)
        precomp_list.append(precomp)
    return precomp_list
precomp_list=precomputation(L_list,m,t)


# ## Recovery

# In[19]:


def Recover_pairs(H_wt_list,L_list,m,t):
    recov_list=[]
    for j in range(len(H_wt_list)):
        H_wt=H_wt_list[j]
        H_F2_T = list(map(list, zip(*H_wt)))
        recovered_pairs = {}
        precomp = precomputation(L_list,m,t)[j]  # computed once

        i = 0
        for trace in H_F2_T :
            key = tuple(trace)
            if key in precomp:
                alpha, beta = precomp[key]

                g_inv2 = beta

                if g_inv2 == 0:
                    continue

                g_sq = g_inv2^-1
                g_alpha = g_sq^(2^(m-1))

                recovered_pairs[i] = (alpha, g_alpha)
                i += 1
        recov_list.append(recovered_pairs)
    return recov_list
recov_list=Recover_pairs(H_wt_list,L_list,m,t)
#recov_list


# ## Add the noised in the system

# In[20]:


from collections import Counter

def count_good_pairs(d):
    first = [v[0] for v in d.values()]
    c = Counter(first)
    return sum(1 for x in first if c[x] == 1)

import random
def number_of_recovering(a,H_wt_list,L_list,m,t):
    N_list=[]
    noisy_list=[]
    for i in range(len(H_wt_list)):
        H_wt=H_wt_list[i]
        noisy = []
        for row in H_wt:
            new_row = []
            for x in row:
                if random.random() <1-a:
                    x = x + random.choice([1, -1])
                new_row.append(x)
            noisy.append(new_row)
        noisy_list.append(noisy)
    Pairs=Recover_pairs(noisy_list,L_list,m,t)
    for i in range(len(Pairs)):
        pe=count_good_pairs(Pairs[i])*100.0/(t*m)
        if pe>100:pe=100
        N_list.append(pe)
    return a,N_list
a=1
number_of_recovering(a,H_wt_list,L_list,m,t)


# ## Running the attack 100 times with accuracy in interval [0.65,1]

# In[27]:


import numpy as np
a=np.linspace(0.65,1,100)
N=[]
for i in a:
    n=number_of_recovering(i,H_wt_list,L_list,m,t)
    N.append(n)
#N


# ## Plottingof figure 3.2 resuming the attack success in function of accuracy

# In[28]:


import matplotlib.pyplot as plt

def plot_all_curves(N):

    # sort by first coordinate (a)
    N= sorted(N, key=lambda x: x[0])

    # extract x values
    xs = [d[0] for d in N]

    
    ys = list(zip(*[d[1] for d in N]))  # transpose


    for i in range(len(polys)):
        plt.figure()
        plt.plot(xs, ys[i],'.',label=f" with  {polys[i]}")

        plt.xlabel("accuracy of classifier")
        plt.ylabel("attack success")
        plt.legend()
        plt.grid(True)
        plt.savefig(f"Maksuniqplot1.{polys[i]}.png", dpi=300)
        plt.show()


# call
plot_all_curves(N)


# ## Smoth plotting of result .all the curves in the same figures

# In[29]:


import matplotlib.pyplot as plt
import numpy as np

def moving_average_clean(y, window=3):
    y = np.array(y, dtype=float)

    half = window // 2
    y_smooth = []

    for i in range(len(y)):
        start = max(0, i - half)
        end = min(len(y), i + half + 1)
        y_smooth.append(np.mean(y[start:end]))

    return np.array(y_smooth)


def plot_all_curves(N):

    N = sorted(N, key=lambda x: x[0])

    xs = [d[0] for d in N]
    ys = list(zip(*[d[1] for d in N]))

   # plt.figure()

    for i in range(len(polys)):

        y = list(ys[i])

        # smooth WITHOUT altering structure too much
        y_smooth = moving_average_clean(y, window=10)

        plt.plot(xs, y_smooth, label=f"{polys[i]}")

    plt.xlabel("accuracy of classifier")
    plt.ylabel("attack success")
    plt.legend()
    plt.grid(True)

    plt.savefig("Makscommunsmothplot2.1(m=7).png", dpi=300)
    plt.show()


# call
plot_all_curves(N)


# In[ ]:




