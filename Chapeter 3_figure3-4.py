#!/usr/bin/env python
# coding: utf-8

# # Figure 3.3

# ## Create a matrix for decapsulation

# In[22]:


m=6
t=10
def build_H_matrices(data, m, t, g=None):

    all_H = []

    for (K, a, f, L) in data:

        # polynomial ring must be rebuilt per field
        R.<x> = PolynomialRing(K)

        # build g inside SAME ring context
        if g is None:
            g_K = x^10 + x^3 + 1
        else:
            g_K = R(g)   

        n = len(L)
        H = Matrix(K, 2*t, n)

        for j in range(n):

            alpha = L[j]   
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
# build data 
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
# execuuton
# -----------------------
H_list = build_H_matrices(data, m, t)
#H_list


# In[ ]:





# ## Calculate a hamming weight function

# In[23]:


# -----------------------------
# Hamming weight function
# -----------------------------
def hamming_weight_matrices(H_list, m=5):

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
H_wt_list = hamming_weight_matrices(H_list, m=5)

# display results
for k, HW in enumerate(H_wt_list):
    print(f"\nHamming weight matrix {k}:")
    print(HW)


# ## Precomputation

# In[24]:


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

# In[25]:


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


# ## Add noise in the sequence of Hamming weight and evoluation of the discovery number

# In[27]:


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
        pe=count_good_pairs(Pairs[i])*100./(m*t)
        if pe>100:pe=100
        N_list.append(pe)
    return a,N_list
a=1
number_of_recovering(a,H_wt_list,L_list,m,t)


# ## plot it at the same graph the attacks success in functions of accuracy

# In[28]:


import numpy as np
a=np.linspace(0.65,1,100)
N=[]
for i in a:
    n=number_of_recovering(i,H_wt_list,L_list,m,t)
    N.append(n)
#N|


# In[ ]:





# In[29]:


import matplotlib.pyplot as plt

def plot_all_curves(N):

    # sort by first coordinate (a)
    N= sorted(N, key=lambda x: x[0])
    # extract x values
    xs = [d[0] for d in N]

    
    ys = list(zip(*[d[1] for d in N]))  # transpose
    #print(ys[1])
    #for x in range(len(ys[1])):
     #   if ys[1][x]>6.25:ys[1][x]=6.25
    #plt.figure()

    for i in range(len(polys)):
        plt.figure()
        plt.plot(xs, ys[i],'.', label=f" with  {polys[i]}")
        
        plt.xlabel("accuracy of classifier")
        plt.ylabel("attack success")
        plt.legend()
        plt.grid(True)
        plt.savefig(f"Maksuniqplot1.{polys[i]}.png", dpi=300)
        plt.show()


# call
plot_all_curves(N)


# In[ ]:





# # Figure 3.4

# ## Create a matrix for decapsulation

# In[1]:


m = 9
t = 20

def build_H_matrices(data, m, t, g=None):

    all_H = []

    for (K, a, f, L) in data:

        # IMPORTANT: polynomial ring must be rebuilt per field
        R.<x> = PolynomialRing(K)

        # build g inside SAME ring context
        if g is None:
            g_K = x^20+x^3 +x+ 1
        else:
            g_K = R(g)

        n = len(L)
        H = Matrix(K, 2*t, n)

        for j in range(n):

            alpha = L[j]

            g_alpha = g_K(alpha)

            val = K(0) if g_alpha == 0 else g_alpha^-2

            powers = [K(1)]
            for i in range(1, 2*t):
                powers.append(powers[-1] * alpha)

            for i in range(2*t):
                H[i, j] = powers[i] * val

        all_H.append(H)

    return all_H


# -------------------------------------------------
# build irreducible polynomials over GF(2)
# -------------------------------------------------
F2 = GF(2)
R0.<x> = PolynomialRing(F2)

irreducibles = []

for i in range(2^m):

    coeffs = [(i >> j) & 1 for j in range(m)]

    f = x^m + sum(coeffs[j]*x^j for j in range(m))

    if f.is_irreducible():

        K.<a> = GF(2^m, modulus=f)

        order = a.multiplicative_order()

        irreducibles.append((f, order))


# -------------------------------------------------
# primitive polynomial
# -------------------------------------------------
primitive_poly = None

for f, order in irreducibles:

    if order == 2^m - 1:
        primitive_poly = f
        primitive_order = order
        break


# -------------------------------------------------
# irreducible polynomial with SMALLEST multiplicative order
# -------------------------------------------------
min_poly = None
min_order = Infinity

for f, order in irreducibles:

    if order < min_order:
        min_order = order
        min_poly = f


# -------------------------------------------------
# polys contains EXACTLY two polynomials
# -------------------------------------------------
polys = [primitive_poly, min_poly]


# -------------------------------------------------
# build data
# -------------------------------------------------
data = []
L_list = []

for f in polys:

    K.<a> = GF(2^m, modulus=f)

    L = list(K)

    data.append((K, a, f, L))
    L_list.append(L)


# -------------------------------------------------
# run
# -------------------------------------------------
H_list = build_H_matrices(data, m, t)
print(H_list)

# -------------------------------------------------
# display info
# -------------------------------------------------
print("Selected polynomials:\n")

for f in polys:

    K.<a> = GF(2^m, modulus=f)

    print("Polynomial =", f)
    print("Multiplicative order =", a.multiplicative_order())
    print()


# ## Calculate a hamming weight function

# In[2]:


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

# In[10]:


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

# In[11]:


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
recov_list


# ## Add noise in the sequence of Hamming weight and evoluation of the discovery number

# In[ ]:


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
        pe=count_good_pairs(Pairs[i])* 1.0 / (m * t)
        if pe>1:pe=1
        N_list.append(pe)
    return a,N_list
a=1
number_of_recovering(a,H_wt_list,L_list,m,t)


# ## Running the attack 100 times with accuracy in interval [0.65,1]

# In[ ]:


import numpy as np
a=np.linspace(0.65,1,100)
N=[]
for i in a:
    n=number_of_recovering(i,H_wt_list,L_list,m,t)
    N.append(n)
#N


# ## First plot

# In[9]:


import matplotlib.pyplot as plt

def plot_all_curves(N):

    # sort by first coordinate (a)
    N= sorted(N, key=lambda x: x[0])

    # extract x values
    xs = [d[0] for d in N]

    
    ys = list(zip(*[d[1] for d in N]))  # transpose

    plt.figure()

    for i in range(len(ys)):
        #plt.figure()
        plt.plot(xs, ys[i],label=f" with  {polys[i]}")
        
    plt.xlabel("accuracy of classifier  (100 steps)")
    plt.ylabel("attack success")
    plt.legend()
    plt.grid(True)
    plt.savefig("Makscommunplot2.3pr(m=9).png", dpi=300)
    plt.show()


# call
plot_all_curves(N)


# ## Running the attack 500 times with accuracy in interval [0.65,1]

# In[8]:


import numpy as np
a=np.linspace(0.65,1,500)
N=[]
for i in a:
    n=number_of_recovering(i,H_wt_list,L_list,m,t)
    N.append(n)
#N


# ## Second plot

# In[9]:


import matplotlib.pyplot as plt

def plot_all_curves(N):

    # sort by first coordinate (a)
    N= sorted(N, key=lambda x: x[0])

    # extract x values
    xs = [d[0] for d in N]

    
    ys = list(zip(*[d[1] for d in N]))  # transpose

    plt.figure()

    for i in range(len(ys)):
        #plt.figure()
        plt.plot(xs, ys[i],label=f" with  {polys[i]}")
        
    plt.xlabel("accuracy of classifier  (500 steps)")
    plt.ylabel("attack success")
    plt.legend()
    plt.grid(True)
    plt.savefig("Makscommunplot2.4pr(m=9).png", dpi=300)
    plt.show()


# call
plot_all_curves(N)


# In[ ]:





# # Recommadation of polynomials

# In[32]:


m = 9
t = 20

# -------------------------------------------------
# Base field
# -------------------------------------------------
F2 = GF(2)
R.<x> = PolynomialRing(F2)

# irreducible polynomial
f =x^9+x^8+x^7+x^6+x^5+x^4+x^3+x+1

# extension field GF(2^5)
K.<a> = GF(2^m, modulus=f)

# support
L = list(K)

# -------------------------------------------------
# Goppa polynomial
# -------------------------------------------------
S.<x> = PolynomialRing(K)

g = x^20+x^3 + 1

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


# In[33]:


from collections import Counter

# Your dictionary
# Extract the first value from each tuple
first_values = [v[0] for v in recov_list.values()]

# Count occurrences
counts = Counter(first_values)

# Display results
for value, count in counts.items():
    print(f"{value} : {count}")


# In[ ]:





# In[ ]:





# In[40]:


# ============================================================
# Parameters
# ============================================================

m = 9
t = 20

# ============================================================
# Polynomial ring over GF(2)
# ============================================================

F2 = GF(2)
R.<x> = PolynomialRing(F2)

# ============================================================
# Four irreducible polynomials
# ============================================================

polys = {

    # --------------------------------------------------------
    # Small density
    # --------------------------------------------------------

    "f1_min" : x^9 + x^4 + 1,

    "f2_min" : x^9 + x + 1,

    # --------------------------------------------------------
    # Large density
    # --------------------------------------------------------

    "f3_max" : x^9 + x^8 + x^7 + x^6 + x^5 + x^2 + 1,
    

    "f4_max" : x^9 + x^8 + x^7 + x^5 + x^4 + x^2 + 1
}

# ============================================================
# Hamming weight
# ============================================================

def wt(z, m):

    val = z.integer_representation()

    return bin(val)[2:].zfill(m).count('1')

# ============================================================
# Density of polynomial
# ============================================================

def density(f):

    return len(f.dict())

# ============================================================
# Build precomputation dictionary
#
# key   = Hamming-weight trace
# value = list of pairs (alpha,beta)
# ============================================================

def precomputation_collision(L, m, t):

    precomp = {}

    for alpha in L:

        for beta in L:

            weight_list = []

            for i in range(2*t):

                val = alpha^i * beta

                weight_list.append(wt(val, m))

            key = tuple(weight_list)

            if key not in precomp:
                precomp[key] = []

            precomp[key].append((alpha, beta))

    return precomp

# ============================================================
# Collision statistics
# ============================================================

def collision_statistics(precomp):

    total_keys = len(precomp)

    collision_keys = 0

    total_collisions = 0

    max_collision_size = 0

    distribution = {}

    for key, values in precomp.items():

        s = len(values)

        if s > 1:

            collision_keys += 1

            total_collisions += (s - 1)

            max_collision_size = max(max_collision_size, s)

            if s not in distribution:
                distribution[s] = 0

            distribution[s] += 1

    return {
        "total_keys"         : total_keys,
        "collision_keys"     : collision_keys,
        "total_collisions"   : total_collisions,
        "max_collision_size" : max_collision_size,
        "distribution"       : distribution
    }

# ============================================================
# Main experiment
# ============================================================

results = {}

for name, f in polys.items():

    print("\n================================================")
    print("Polynomial :", name)
    print("f(x) =", f)

    # --------------------------------------------------------
    # Check irreducibility
    # --------------------------------------------------------

    print("Irreducible :", f.is_irreducible())

    if not f.is_irreducible():

        print("Skipping reducible polynomial.")
        continue

    print("Primitive   :", f.is_primitive())

    dens = density(f)

    print("Density     :", dens)

    # --------------------------------------------------------
    # Build GF(2^m)
    # --------------------------------------------------------

    K.<a> = GF(2^m, modulus=f)

    # --------------------------------------------------------
    # Support
    # --------------------------------------------------------

    L = list(K)

    # --------------------------------------------------------
    # Precomputation
    # --------------------------------------------------------

    print("Computing precomputation table...")

    precomp = precomputation_collision(L, m, t)

    # --------------------------------------------------------
    # Collision statistics
    # --------------------------------------------------------

    stats = collision_statistics(precomp)

    results[name] = stats

    # --------------------------------------------------------
    # Display results
    # --------------------------------------------------------

    print("Total keys           :", stats["total_keys"])

    print("Collision keys       :", stats["collision_keys"])

    print("Total collisions     :", stats["total_collisions"])

    print("Maximum multiplicity :", stats["max_collision_size"])

    print("Collision distribution:")

    for k in sorted(stats["distribution"]):

        print("   multiplicity", k, ":", stats["distribution"][k])

# ============================================================
# Final comparison
# ============================================================

print("\n")
print("================================================")
print("FINAL COMPARISON")
print("================================================")

for name, f in polys.items():

    if name not in results:
        continue

    stats = results[name]

    print("\nPolynomial :", name)

    print("Density                :", density(f))

    print("Collision keys         :", stats["collision_keys"])

    print("Total collisions       :", stats["total_collisions"])

    print("Maximum collision size :", stats["max_collision_size"])


# In[ ]:





# In[1]:


# ============================================================
# Collision experiments for several parameters (m,t)
#
# Modified version:
# -> uses MAXIMUM COLLISION multiplicity
# instead of TOTAL COLLISIONS
# ============================================================

# ============================================================
# Parameters to test
# ============================================================

parameter_sets = [

    (5, 4),
    (7, 8),
    (9, 20),
    (11, 25)
]

# ============================================================
# Base field
# ============================================================

F2 = GF(2)
R.<x> = PolynomialRing(F2)

# ============================================================
# Polynomial database
# ============================================================

poly_database = {

    5 : {

        "sparse1" : x^5 + x^2 + 1,
        "sparse2" : x^5 + x^4 + x^2 + x + 1,

        "dense1"  : x^5 + x^4 + x^3 + x + 1,
        "dense2"  : x^5 + x^4 + x^3 + x^2 + 1
    },

    7 : {

        "sparse1" : x^7 + x + 1,
        "sparse2" : x^7 + x^3 + 1,

        "dense1"  : x^7 + x^6 + x^5 + x^2 + 1,
        "dense2"  : x^7 + x^6 + x^5 + x^4 + x^2 + x + 1
    },

    9 : {

        "sparse1" : x^9 + x^4 + 1,
        "sparse2" : x^9 + x + 1,

        "dense1"  : x^9 + x^8 + x^7 + x^6 + x^5 + x^2 + 1,
        "dense2"  : x^9 + x^8 + x^7 + x^5 + x^4 + x^2 + 1
    },

    11 : {

        "sparse1" : x^11 + x^2 + 1,
        "sparse2" : x^11 + x^9 + 1,

        "dense1"  : x^11 + x^10 + x^9 + x^7 + x^6 + x^5 + 1,
        "dense2"  : x^11 + x^10 + x^9 + x^8 + x^5 + x^2 + 1
    }
}

# ============================================================
# Hamming weight
# ============================================================

def wt(z, m):

    val = z.integer_representation()

    return bin(val)[2:].zfill(m).count('1')

# ============================================================
# Polynomial density
# ============================================================

def density(f):

    return len(f.dict())

# ============================================================
# Precomputation dictionary
#
# key   = Hamming-weight trace
# value = multiplicity
# ============================================================

def precomputation_collision(L, m, t):

    precomp = {}

    for alpha in L:

        for beta in L:

            trace = []

            for i in range(2*t):

                val = alpha^i * beta

                trace.append(wt(val, m))

            key = tuple(trace)

            if key not in precomp:
                precomp[key] = 0

            precomp[key] += 1

    return precomp

# ============================================================
# Collision statistics
#
# We now focus on:
# -> maximum collision multiplicity
# ============================================================

def collision_statistics(precomp):

    distinct_traces = len(precomp)

    max_collision = max(precomp.values())

    number_max_collision_classes = 0

    for v in precomp.values():

        if v == max_collision:

            number_max_collision_classes += 1

    return {

        "distinct_traces" : distinct_traces,
        "max_collision"   : max_collision,
        "max_classes"     : number_max_collision_classes
    }

# ============================================================
# Main experiments
# ============================================================

for (m, t) in parameter_sets:

    print("\n")
    print("====================================================")
    print("EXPERIMENT FOR m =", m, ", t =", t)
    print("====================================================")

    polys = poly_database[m]

    results = {}

    # --------------------------------------------------------
    # Test all polynomials
    # --------------------------------------------------------

    for name, f in polys.items():

        print("\nTesting", name)

        # ----------------------------------------------------
        # Check irreducibility
        # ----------------------------------------------------

        if not f.is_irreducible():

            print("Reducible polynomial -> skipped")
            continue

        # ----------------------------------------------------
        # Build field GF(2^m)
        # ----------------------------------------------------

        K.<a> = GF(2^m, modulus=f)

        L = list(K)

        # ----------------------------------------------------
        # Precomputation
        # ----------------------------------------------------

        precomp = precomputation_collision(L, m, t)

        # ----------------------------------------------------
        # Statistics
        # ----------------------------------------------------

        stats = collision_statistics(precomp)

        results[name] = {

            "density" : density(f),
            "stats"   : stats
        }

    # ========================================================
    # Final comparison table
    # ========================================================

    print("\n")
    print("FINAL COMPARISON TABLE")
    print("----------------------------------------------------------------")

    header = "{:<10} {:<10} {:<20} {:<20} {:<20}".format(

        "Polynomial",
        "Density",
        "Distinct traces",
        "Max collision",
        "Nb max classes"
    )

    print(header)

    print("-"*90)

    for name in results:

        s = results[name]["stats"]

        row = "{:<10} {:<10} {:<20} {:<20} {:<20}".format(

            name,
            results[name]["density"],
            s["distinct_traces"],
            s["max_collision"],
            s["max_classes"]
        )

        print(row)


# In[ ]:




