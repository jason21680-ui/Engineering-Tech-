import sys

# Increase recursion depth for deep matching searches
sys.setrecursionlimit(2000)

def can_match(n, f_val):
    """
    Returns True if we can match every k in {1..n} to a unique multiple in (n, n+f_val].
    """
    # Build Adjacency List: k pointing to its multiples in range
    adj = {k: [] for k in range(1, n + 1)}
    
    # We are looking in the interval (n, n + f_val]
    # i.e., integers x such that n < x <= n + f_val
    interval_start = n + 1
    interval_end = n + f_val
    
    for k in range(1, n + 1):
        # Find first multiple of k >= interval_start
        # If interval_start % k == 0, it's interval_start
        # Else it is (interval_start // k + 1) * k
        start_mult = interval_start
        if start_mult % k != 0:
            start_mult = (interval_start // k + 1) * k
            
        for val in range(start_mult, interval_end + 1, k):
            adj[k].append(val)

    # DFS augmenting paths
    match = {} # Maps value -> divisor
    
    def dfs(u, visited):
        for v in adj[u]:
            if v not in visited:
                visited.add(v)
                # If v is unassigned OR we can reassign its current owner
                if v not in match or dfs(match[v], visited):
                    match[v] = u
                    return True
        return False

    # Try to find a match for every divisor k
    matches_found = 0
    for i in range(1, n + 1):
        if dfs(i, set()):
            matches_found += 1
    
    return matches_found == n

def solve_710():
    print("--- DIVISIBILITY MATCHING ---")
    print(f"{'n':<5} | {'f(n)':<6} | {'Ratio':<6}")
    print("-" * 45)
    
    # We scan a range to see the growth curve
    for n in range(5, 45, 5): 
        # Start search for f(n)
        # Distinct matches need at least n slots
        f_n = n
        while not can_match(n, f_n):
            f_n += 1
            
        ratio = f_n / n
        # We output raw data for analysis
        print(f"{n:<5} | {f_n:<6} | {ratio:.3f}  ")

if __name__ == "__main__":
    solve_710()
