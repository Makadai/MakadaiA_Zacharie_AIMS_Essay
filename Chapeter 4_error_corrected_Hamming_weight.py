#!/usr/bin/env python
# coding: utf-8

# # Result of Example 4.1.1 of essay

# ## Berlekamp-Massey algorithm

# In[1]:


from sage.matrix.berlekamp_massey import berlekamp_massey


# In[2]:


ListSequence=[[1, 0, 1, 1, 1, 0],
              [0, 1, 1, 1, 0, 0],
              [1, 1, 1, 0, 0, 1],
              [1, 1, 0, 0, 1, 0],
              [1, 0, 0, 1, 0, 1],
              [0, 0, 1, 0, 1, 1],
             [0, 1, 0, 1, 1, 1]]
polys=[]
for w in range(7):
    b=berlekamp_massey(ListSequence[w])
    polys.append((w,b))
polys


# ## reconstruction sequences

# In[12]:


F2 = GF(2)
R  = PolynomialRing(F2, 'Y')
Y  = R.gen()

# ─────────────────────────────────────────────────────────────
# Bidirectional LFSR function
# ─────────────────────────────────────────────────────────────
def lfsr_bidirectional(poly, w, i, total_length):

    F2 = GF(2)
    L  = len(poly) - 1

    # -------------------------
    # backward reconstruction
    # -------------------------
    bwd_state = [F2(int(b)) for b in w[:L]]
    bwd = []

    for step in range(i):

        # For Y^3 + Y + 1:
        # s_n = s_{n+3} + s_{n+1}

        prev = bwd_state[2] + bwd_state[0]

        bwd.insert(0, prev)

        bwd_state = [prev] + bwd_state[:-1]

    # -------------------------
    # forward reconstruction
    # -------------------------
    fwd = [F2(int(b)) for b in w]

    while len(fwd) < total_length - i:

        # s_{n+3} = s_{n+1} + s_n
        nxt = fwd[-3] + fwd[-2]

        fwd.append(nxt)

    return bwd, fwd[len(w):]

# ─────────────────────────────────────────────────────────────
# Data from the table
# ─────────────────────────────────────────────────────────────
total_length = 12

# Correct feedback polynomial: Y^3 + Y + 1
poly = [F2(1), F2(1), F2(0), F2(1)]

windows_data = [
    (0, [1,0,1,1,1,0], poly),
    (1, [0,1,1,1,0,0], poly),
    (2, [1,1,1,0,0,1], poly),
    (3, [1,1,0,0,1,0], poly),
    (4, [1,0,0,1,0,1], poly),
    (5, [0,0,1,0,1,1], poly),
    (6, [0,1,0,1,1,1], poly),
]

poly_labels = {
    0: "Y^3+Y+1",
    1: "Y^3+Y+1",
    2: "Y^3+Y+1",
    3: "Y^3+Y+1",
    4: "Y^3+Y+1",
    5: "Y^3+Y+1",
    6: "Y^3+Y+1",
}

# Noisy and true sequences
W2_noisy = [F2(b) for b in [1,0,1,1,1,0,0,1,0,1,1,1]]
W2_true  = [F2(b) for b in [1,0,1,1,1,0,0,1,0,1,1,1]]

# ─────────────────────────────────────────────────────────────
# Compute reconstructed sequences and distances
# ─────────────────────────────────────────────────────────────
results = []

for (i, w, poly) in windows_data:

    w_F2 = [F2(b) for b in w]

    bwd, fwd = lfsr_bidirectional(poly, w_F2, i, total_length)

    full_seq = bwd + w_F2 + fwd

    # truncate in case length exceeds total_length
    full_seq = full_seq[:total_length]

    d_noisy = sum(1 for a, b in zip(full_seq, W2_noisy) if a != b)

    results.append((i, full_seq, d_noisy))

results


# In[ ]:





# # Result of Example 4.1.2 of essay

# ## Berlekamp-Massey algorithm

# In[13]:


from sage.matrix.berlekamp_massey import berlekamp_massey


# In[14]:


ListSequence=[[0, 1, 1, 1, 1, 0],
              [1, 1, 1, 1, 0, 0],
              [1, 1, 1, 0, 0, 1],
              [1, 1, 0, 0, 1, 0],
              [1, 0, 0, 1, 0, 0],
              [0, 0, 1, 0, 0, 1],
             [0, 1, 0, 0, 1, 1]]
polys=[]
for w in range(7):
    b=berlekamp_massey(ListSequence[w])
    polys.append((w,b))
polys


# ## reconstruction sequences

# In[21]:


F2 = GF(2)
R  = PolynomialRing(F2, 'Y')
Y  = R.gen()

# ─────────────────────────────────────────────────────────────
# Bidirectional LFSR function
# ─────────────────────────────────────────────────────────────
def lfsr_bidirectional(poly, w, i, total_length):
    F2 = GF(2)
    L  = len(poly) - 1
    bwd_state = [F2(int(b)) for b in w[:L]]
    bwd       = []
    for step in range(i):
        prev = F2(int(sum(poly[j] * bwd_state[j-1]
                          for j in range(1, L+1))))
        bwd.insert(0, prev)
        bwd_state = [prev] + bwd_state[:-1]
    fwd = [F2(int(b)) for b in w]
    while len(fwd) < total_length - i:
        nxt = F2(int(sum(poly[j] * fwd[-j]
                         for j in range(1, L+1))))
        fwd.append(nxt)
    return bwd, fwd[len(w):]

# ─────────────────────────────────────────────────────────────
# Data from the table
# ─────────────────────────────────────────────────────────────
total_length = 12

windows_data = [
    (0, [0,1,1,1,1,0], [F2(1),F2(1)]),                    # Y+1
    (1, [1,1,1,1,0,0], [F2(1),F2(1)]),                    # Y+1
    (2, [1,1,1,0,0,1], [F2(1),F2(1),F2(0),F2(1)]),        # Y^3+Y+1
    (3, [1,1,0,0,1,0], [F2(1),F2(1),F2(0),F2(1)]),        # Y^3+Y+1
    (4, [1,0,0,1,0,0], [F2(1),F2(0),F2(0),F2(1)]),        # Y^3+1
    (5, [0,0,1,0,0,1], [F2(1),F2(0),F2(0),F2(1)]),        # Y^3+1
    (6, [0,1,0,0,1,1], [F2(1),F2(1),F2(1),F2(1)]),        # Y^3+Y^2+1
]

poly_labels = {
    0: "Y+1",
    1: "Y+1",
    2: "Y^3+Y+1",
    3: "Y^3+Y+1",
    4: "Y^3+1",
    5: "Y^3+1",
    6: "Y^3+Y^2+1",
}

# Noisy and true sequences
W2_noisy = [F2(b) for b in [0,1,1,1,1,0,0,1,0,0,1,1]]
W2_true  = [F2(b) for b in [1,0,1,1,1,0,0,1,0,1,1,1]]

# ─────────────────────────────────────────────────────────────
# Compute reconstructed sequences and distances
# ─────────────────────────────────────────────────────────────
results = []
for (i, w, poly) in windows_data:
    w_F2     = [F2(b) for b in w]
    bwd, fwd = lfsr_bidirectional(poly, w_F2, i, total_length)
    full_seq = bwd + w_F2 + fwd
    d_noisy  = sum(1 for a,b in zip(full_seq, W2_noisy) if a != b)
    results.append((i, full_seq, d_noisy))
results   


# In[ ]:




