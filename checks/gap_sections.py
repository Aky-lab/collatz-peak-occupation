import close_pairs


def patterns(F):
    # A has k=2, B and D have k=4. Only B excludes multiplier 1.
    for n,x,_ in close_pairs.pieces():
        word = ""
        for _ in range(n):
            k = 2 if 3*x < 4 else 4
            word += "A" if k == 2 else "B" if 4*x > F else "D"
            x = x*3/k
        # Both left endpoints of the next return have multiplier 1 allowed.
        assert 4*x <= F
        yield word+"A"
