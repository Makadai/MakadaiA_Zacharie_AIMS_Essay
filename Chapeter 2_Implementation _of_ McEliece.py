#!/usr/bin/env python
# coding: utf-8

# # Chapter 2:Implementation of McEliece cryptosystem

# ## Goppa code

# In[8]:


# Parameters
m = 3                # extension degree
n =8           # code length (<= 2^m)
t = 2               # error-correcting capability

# Field
F= GF(2^m,name='a')

# Support L (distinct elements)
L = list(F)[:n]
print(f'L={L}')
# Polynomial ring
R.<x> = F[]

# Irreducible Goppa polynomial of degree t
g = R.irreducible_element(t)
print(f'the monic irreducible poly:g={g}')
# Key Generation (Goppa code) 
C = codes.GoppaCode(g, L)
k = C.dimension()
print("Code parameters [n, k]:", C.length(), k)

# Message
m_vec = vector(GF(2), [ZZ.random_element(2) for _ in range(k)])
print("Message m:", m_vec)

# Encoding 
c = C.encode(m_vec)
print("Codeword c:", c)

# Encryption (add error of weight <= t) 
e = vector(GF(2), [0]*n)
error_positions = sample(range(n), t)
for i in error_positions:
    e[i] = 1

r = c + e
print("Error e:", e)
print("Received r:", r)

# Decryption (decoding) 
#c_dec = C.decode(r)
c_dec = min(C, key=lambda cw: (cw + r).hamming_weight())
m_dec = C.unencode(c_dec)

print("Decoded codeword:", c_dec)
print("Recovered message:", m_dec)

# --- Check ---
print("Successful recovery:", m_vec == m_dec)


# ## McEliece Cryptosystem

# ### Key generation

# In[36]:


import numpy as np
# Parameters
m = 3                # extension degree
n =8           # code length (<= 2^m)
t = 2               # error-correcting capability

# Field
F = GF(2^m, name='a')

# Support L (distinct elements)
L = list(F)[:n]
print('L=',L)
# Polynomial ring
R.<x> = F[]

# Irreducible Goppa polynomial of degree t
g = R.irreducible_element(t)
print('g=',g)
# construction of private check parity matrix
#inverse function
def inverse(L,x):
    for i in L:
        if i*x==1:return i 
#H matrix now
H=[[inverse(L,g(L[i])) for i in range(n)],[(L[i])*(inverse(L,g(L[i])))for i in range(n)]]
H=Matrix(H)
print(f'The private check parity matrix is given by:')
print(f'H={H}')

#transformation of matrix over field F2


# ### Conversion of private key over $F_2$

# In[20]:


# --- Field ---
F = GF(2^3,name='a')
a = F.gen()
m = 3

# --- Your matrix ---
H = Matrix(F, [
    [a^2 + 1, 1, 1, a + 1, a^2 + 1, a, a + 1, a],
    [0, a, a^2, a^2 + 1, a + 1, a^2 + 1, a^2, a]
])

print("H over GF(2^3):")
print(H)

# --- Convert element to binary vector ---
def to_binary(elem):
    coeffs = elem.polynomial().coefficients(sparse=False)
    # pad to length m
    return coeffs + [0]*(m - len(coeffs))

# --- Expand matrix ---
rows_bin = []

for row in H.rows():
    row_vectors = [to_binary(e) for e in row]
    
    for i in range(m):
        rows_bin.append([vec[i] for vec in row_vectors])

H_bin = Matrix(GF(2), rows_bin)

print("\nH over GF(2):")
print(H_bin)


# ### computation of public key

# In[48]:


# Define matrix over GF(2)
H = Matrix(GF(2), [
[1,1,1,1,1,0,1,0],
[0,0,0,1,0,1,1,1],
[1,0,0,0,1,0,0,0],
[0,0,0,1,1,1,0,0],
[0,1,0,0,1,0,0,1],
[0,0,1,1,0,1,1,0]
])

# Row-reduced echelon form
H_rref = H.echelon_form()
#print("Row echelon form:")
#print(H_rref)

# To get systematic form [I | P], also track column pivots
pivots = H_rref.pivots()
#print("Pivot columns:", pivots)

# Permute columns so pivots come first
perm = list(pivots) + [j for j in range(H.ncols()) if j not in pivots]
H_sys = H[:, perm].echelon_form()

print("public parity check matrix pk is H_pub")
print(H_sys)


# ## Encapsulation 

# In[58]:


import numpy as np

# Define the public parity-check matrix H_pub
H_pub = np.array([
    [1, 0, 0, 0, 0, 0, 1, 1],
    [0, 1, 0, 0, 0, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 0, 1],
    [0, 0, 0, 1, 0, 0, 0, 1],
    [0, 0, 0, 0, 1, 0, 1, 1],
    [0, 0, 0, 0, 0, 1, 1, 0]
], dtype=int)

n = H_pub.shape[1]   # code length
t = 2                 # choose a small error weight

# Step 1: Generate a random error vector of weight t
def random_error_vector(n, t):
    e = np.zeros(n, dtype=int)
    ones_pos = np.random.choice(n, t, replace=False)
    e[ones_pos] = 1
    return e

e = random_error_vector(n, t)
print("Random error vector e:", e)

# Step 2: Compute the syndrome (ciphertext)
s = H_pub @ e % 2  # modulo 2 arithmetic
print("Syndrome s (ciphertext):", s)

# Step 3: Derive a shared key from the error vector
# Here, we simply use a hash function
import hashlib

def derive_key(e):
    e_bytes = bytes(e.tolist())
    return hashlib.sha256(e_bytes).hexdigest()

shared_key = derive_key(e)
print("Derived shared key:", shared_key)


# ## Berlekamp-Massey algorithm for error-locator polynomial

# In[1]:


from sage.matrix.berlekamp_massey import berlekamp_massey
berlekamp_massey([1,0,0,1,1,0,0,0])


# ## Decapsulation 

# In[59]:


import numpy as np
import hashlib
import itertools

# Private parity-check matrix
H_priv = np.array([
    [1, 0, 0, 0, 0, 0, 1, 1],
    [0, 1, 0, 0, 0, 0, 1, 0],
    [0, 0, 1, 0, 0, 0, 0, 1],
    [0, 0, 0, 1, 0, 0, 0, 1],
    [0, 0, 0, 0, 1, 0, 1, 1],
    [0, 0, 0, 0, 0, 1, 1, 0]
], dtype=int)

# Received syndrome (ciphertext)
s = np.array([1, 0, 0, 1, 1, 0], dtype=int)

n = H_priv.shape[1]
t = 2  # assumed weight of error vector

# Brute-force search for the error vector of weight t
def syndrome_decode(H, s, t):
    for ones_pos in itertools.combinations(range(n), t):
        e = np.zeros(n, dtype=int)
        e[list(ones_pos)] = 1
        s_test = H @ e % 2
        if np.array_equal(s_test, s):
            return e
    return None

# Recover the error vector
e_decoded = syndrome_decode(H_priv, s, t)
print("Decoded error vector e:", e_decoded)

# Derive the shared key from the recovered error
def derive_key(e):
    e_bytes = bytes(e.tolist())
    return hashlib.sha256(e_bytes).hexdigest()

shared_key_dec = derive_key(e_decoded)
print("Recovered shared key:", shared_key_dec)

