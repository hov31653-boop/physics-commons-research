for d in range(1, 33):
    for m in (1,2,5,100):
        R=2*m*(3*d)**(d-1)
        B=d*R
        assert R**d > m*(2*B+1)**(d-1)
        assert (B*d)**d == B**d*d**d
        assert (2+d**d*B**(d-1)-2)==d**d*B**(d-1)
print("128 parameter checks passed. No optimization or quantifier elimination performed.")
