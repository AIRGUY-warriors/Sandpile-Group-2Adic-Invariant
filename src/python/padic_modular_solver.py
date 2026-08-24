import time
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# =====================================================================
# We restrict all calculations to the modulo 2^K world.
# K = 4096 provides massive precision even for large grids.
# =====================================================================
K = 4096 
MOD = 1 << K

def get_nu2(x):
    """
    Fast bitwise extraction of the 2-adic valuation (number of trailing zeros).
    """
    if x == 0: return 999999
    return (x & -x).bit_length() - 1

def make_padic(x):
    """
    Converts a standard integer into a 2-adic representation: (u, v) 
    which represents u * 2^v, where 'u' is strictly an odd integer (or 0).
    """
    if x == 0: return 0, 999999
    x = x % MOD
    if x == 0: return 0, 999999
    v = get_nu2(x)
    u = x >> v
    return u, v

def div_padic(u1, v1, u2, v2):
    """
    2-adic Division: (u1 * 2^v1) / (u2 * 2^v2)
    Since u2 is guaranteed to be odd, its modular inverse always exists.
    """
    if u2 == 0: raise ZeroDivisionError("Singular Matrix Detected!")
    inv_u2 = pow(u2, -1, MOD)
    return (u1 * inv_u2) % MOD, v1 - v2

def generate_heatmap(grid_data, m, n, max_v2):
    """
    Generates and saves a high-resolution 2-adic valuation heatmap.
    """
    fig_width = max(8, n * 0.4)
    fig_height = max(7, m * 0.4)
    
    plt.figure(figsize=(fig_width, fig_height))
    
    # Use YlGnBu (Yellow-Green-Blue) to match the requested academic style
    im = plt.imshow(grid_data, cmap='YlGnBu', aspect='equal')
    
    cbar = plt.colorbar(im, fraction=0.046, pad=0.04)
    cbar.set_label('v_2 (Power of 2)', rotation=270, labelpad=15)
    
    plt.title(f'Fractal-like 2-adic Valuation Heatmap ({m}x{n} Grid)', fontsize=16, pad=15)
    
    # Add text annotations only if the grid is small enough to be readable
    if m <= 31 and n <= 31:
        threshold = max_v2 / 2.0
        for i in range(m):
            for j in range(n):
                val = grid_data[i, j]
                color = 'white' if val > threshold else 'black'
                fontsize = max(6, 14 - max(m, n) // 3)
                plt.text(j, i, str(val), ha='center', va='center', color=color, fontsize=fontsize)
    
    # Remove axis ticks for a cleaner look
    plt.xticks([])
    plt.yticks([])
    
    filename = f'heatmap_{m}x{n}.png'
    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"✅ Image successfully saved as '{filename}'")

def solve_sandpile_modular(m, n):
    N = m * n
    
    M = [[(0, 999999) for _ in range(N + 1)] for _ in range(N)]
    
    for i in range(m):
        for j in range(n):
            k = i * n + j
            M[k][k] = make_padic(4) 
            
            if i > 0: M[k][(i-1)*n + j] = make_padic(-1)
            if i < m - 1: M[k][(i+1)*n + j] = make_padic(-1)
            if j > 0: M[k][i*n + j - 1] = make_padic(-1)
            if j < n - 1: M[k][i*n + j + 1] = make_padic(-1)
            
            M[k][N] = make_padic(1)
            
    start_time = time.time()
    
    # ---------------------------------------------------------
    # Highly Optimized Gaussian Elimination
    # ---------------------------------------------------------
    for c in range(N):
        best_r = c
        min_v = M[c][c][1]
        for r in range(c + 1, N):
            if M[r][c][1] < min_v:
                min_v = M[r][c][1]
                best_r = r
                
        if min_v == 999999:
            print("Error: Matrix is singular and cannot be inverted!")
            return -1
            
        if best_r != c:
            M[c], M[best_r] = M[best_r], M[c]
            
        p_u, p_v = M[c][c]
        for j in range(c, N + 1):
            if M[c][j][0] != 0:
                M[c][j] = div_padic(M[c][j][0], M[c][j][1], p_u, p_v)
                
        row_c = M[c]
        for i in range(c + 1, N):
            f_u, f_v = M[i][c]
            if f_u == 0: continue
            
            row_i = M[i]
            for j in range(c, N + 1):
                c_u, c_v = row_c[j]
                if c_u == 0: continue
                
                t_u = (f_u * c_u) % MOD
                t_v = f_v + c_v
                
                i_u, i_v = row_i[j]
                if i_u == 0:
                    row_i[j] = (-t_u % MOD, t_v)
                    continue
                    
                t_u = -t_u % MOD
                if i_v < t_v:
                    diff = t_v - i_v
                    shift_val = 0 if diff >= K else 1 << diff
                    sum_u = (i_u + t_u * shift_val) % MOD
                    v_min = i_v
                else:
                    diff = i_v - t_v
                    shift_val = 0 if diff >= K else 1 << diff
                    sum_u = (i_u * shift_val + t_u) % MOD
                    v_min = t_v
                    
                if sum_u == 0:
                    row_i[j] = (0, 999999)
                else:
                    extra_v = (sum_u & -sum_u).bit_length() - 1
                    row_i[j] = (sum_u >> extra_v, v_min + extra_v)
                    
    # ---------------------------------------------------------
    # Back-Substitution & Map Grid Data
    # ---------------------------------------------------------
    x = [(0, 999999)] * N
    max_v2 = 0
    grid_data = np.zeros((m, n), dtype=int)
    
    for i in range(N - 1, -1, -1):
        s_u, s_v = M[i][N]
        for j in range(i + 1, N):
            c_u, c_v = M[i][j]
            x_u, x_v = x[j]
            if c_u == 0 or x_u == 0: continue
            
            t_u = (c_u * x_u) % MOD
            t_v = c_v + x_v
            
            if s_u == 0:
                s_u, s_v = -t_u % MOD, t_v
                continue
                
            t_u = -t_u % MOD
            if s_v < t_v:
                diff = t_v - s_v
                shift_val = 0 if diff >= K else 1 << diff
                sum_u = (s_u + t_u * shift_val) % MOD
                v_min = s_v
            else:
                diff = s_v - t_v
                shift_val = 0 if diff >= K else 1 << diff
                sum_u = (s_u * shift_val + t_u) % MOD
                v_min = t_v
                
            if sum_u == 0:
                s_u, s_v = 0, 999999
            else:
                extra_v = (sum_u & -sum_u).bit_length() - 1
                s_u, s_v = sum_u >> extra_v, v_min + extra_v
                
        x[i] = (s_u, s_v)
        
        # Calculate 2-adic valuation for this specific cell
        cell_v2 = -s_v if (s_u != 0 and s_v < 0) else 0
        
        # Map 1D index 'i' back to 2D coordinates (row, col)
        row = i // n
        col = i % n
        grid_data[row, col] = cell_v2
        
        if cell_v2 > max_v2:
            max_v2 = cell_v2
            
    print("-" * 50)
    print(f" Calculation Successful for Grid Size: {m} x {n}")
    print(f"   Time Elapsed: {time.time()-start_time:.2f} seconds")
    print(f" Final 2-adic Valuation (nu_2(L)): >>> {max_v2} <<<")
    print("-" * 50)
    
    # Trigger the plotting function
    generate_heatmap(grid_data, m, n, max_v2)
    
    # ---------------------------------------------------------
    # Generate CSV Raw Output for the Professor
    # ---------------------------------------------------------
    csv_filename = f'raw_valuation_matrix_{m}x{n}.csv'
    pd.DataFrame(grid_data).to_csv(csv_filename, index=False, header=False)
    print(f"Raw CSV data saved as '{csv_filename}'")
    print("=====================================================\n")
    
    return max_v2

if __name__ == "__main__":
    print("=====================================================")
    print("2-ADIC HEATMAP & DATA EXTRACTOR (MODULO 2^K)")
    print("=====================================================")
    
    target_grids = [
        (7, 23),
        (15, 47),
        (31, 31),
        (63, 63) 
    ]
    
    for m, n in target_grids:
        solve_sandpile_modular(m, n)