"""Exact box witness for the 13 Wine measurements (standard library).

Place this file beside wine.data and run Python 3.11+ with assertions enabled.
The only input used is the recorded data. All checks use rational arithmetic.
The signed integers below only seed a rational right inverse. To obtain such
seeds numerically, take a matrix X whose rows are min-max scaled observations
and Z = [1 X]. For each axis j seek nonnegative vectors p_j and n_j with
Z^T(p_j-n_j) = (0,t e_j) and sum_j Z^T(p_j+n_j) = (1,mean(X)). Maximise t.
Here a numerical solution with t about 0.020393 supplied the nonzero entries
of round(10^9 (p_j-n_j)/(50t)). Row indices start at one. The solver, its
output accuracy and optimality are immaterial to the exact certificate.
"""
from csv import reader
from fractions import Fraction as F
from pathlib import Path

SEEDS = [
    {1: 5820470, 9: 12413701, 51: -8300937, 72: 2686398, 73: 226691, 76: -830663, 95: -435410, 113: -2224376, 114: -2561591, 116: -70607, 121: -8005927, 137: -2903541, 145: -5532931, 147: 11237616, 159: 3470770, 161: -2736071, 168: -2253590},
    {19: 361376, 69: -4802891, 73: -2715468, 85: -1028017, 93: -726175, 100: 2385243, 108: -6352387, 116: 1730603, 124: 4893772, 135: -4390991, 138: 2904985, 142: -2338208, 155: -384211, 159: -5299642, 174: 15762012},
    {22: 9966351, 37: 12638249, 45: -5099931, 48: -2350777, 50: -2580865, 52: 1082211, 63: -1412485, 83: 4782672, 85: 8350591, 96: -1192580, 101: -21464664, 106: -9270603, 113: 7357426, 141: 6036386, 146: -5161841, 155: -1680138},
    {2: -8575852, 22: -2068257, 37: -8299605, 40: -7159029, 42: 7616926, 60: -3204967, 65: -1706280, 73: 11926288, 74: 11224695, 85: -1769078, 94: -1267366, 113: -1435365, 122: 2016150, 127: 210871, 158: 2490870},
    {1: 4426728, 14: -2340337, 15: -9984584, 34: 13622900, 40: 50850, 52: -3383544, 70: 5775645, 72: -133655, 83: -5966369, 90: -11460543, 96: 6800439, 106: 305581, 122: 1496784, 131: 1572786, 160: -782682},
    {52: -3190512, 60: 1027730, 64: 4251695, 69: 5509320, 71: -10083032, 75: 14727006, 107: -17713194, 111: 2863516, 113: -127132, 122: -665200, 144: 4666501, 145: -4209894, 151: -7510842, 159: 3365085, 161: 7088952},
    {14: 2114107, 19: 10787970, 22: -10686938, 62: 436848, 63: 24558, 70: -266319, 75: -11582240, 122: 14718252, 127: 11478358, 133: 3663274, 140: -11849154, 141: -10654879, 147: 10703606, 151: 1332503, 159: -10219948},
    {14: 170363, 22: -1249760, 34: 2796527, 61: 5250774, 68: -6025271, 72: -2154323, 97: -4255091, 106: 12478862, 125: -1671962, 134: -6632249, 142: -5033564, 154: 762756, 156: 2854573, 158: 2708365},
    {14: 11992441, 19: -1122544, 46: -8016243, 53: -6934007, 62: -8379083, 63: -4405886, 69: -3624254, 92: 3099607, 93: 718921, 96: 7419870, 100: 42447, 111: 4128776, 122: -3404280, 125: 3057429, 134: -1113771, 159: 6540577},
    {28: -6210404, 50: 3995100, 69: -2527525, 71: -247042, 85: -4662905, 90: -176680, 122: 461034, 131: -346438, 137: -7495306, 146: -8978556, 147: -7496132, 154: 138746, 159: 504278, 168: 29737098, 176: 3304731},
    {16: 1900390, 52: 641416, 65: 5370176, 72: 4315260, 77: 6276774, 85: -5380630, 100: 437394, 103: -5208010, 116: 11849020, 127: -14080331, 135: -1392330, 146: -3935929, 155: -5840411, 167: 5047211},
    {1: 8551443, 14: -9939243, 22: 8834908, 23: 5885680, 31: -4638582, 60: -431873, 68: 3353350, 69: -1142060, 99: -179924, 106: 459180, 131: -4857504, 134: -12635209, 137: -1969392, 142: 8709228},
    {9: -1532592, 11: 12682702, 28: 20423664, 40: -8660971, 62: -2934966, 67: -1820655, 72: -7928365, 77: -9598961, 88: 269376, 127: -1405261, 137: 551844, 158: 240487, 159: -89312, 173: -196990},
]


def correct(a, w, target):
    """Solve for the residual exactly in the first 14 observations."""
    d = len(a)
    out = [x[:d] + [b-sum(y*z for y,z in zip(x,w))]
           for x,b in zip(a,target)]
    for i in range(d):
        pivot = next(k for k in range(i,d) if out[k][i])
        out[i],out[pivot] = out[pivot],out[i]
        out[i] = [z/out[i][i] for z in out[i]]
        for k in range(d):
            if k != i:
                factor = out[k][i]
                out[k] = [z-factor*y for z,y in zip(out[k],out[i])]
    v = [z+(out[i][-1] if i<d else 0) for i,z in enumerate(w)]
    assert all(sum(y*z for y,z in zip(x,v)) == b for x,b in zip(a,target))
    return v


def check():
    f = Path(__file__).with_name('wine.data')
    points = [[F(1)]+[F(x) for x in r[1:]] for r in reader(f.read_text().splitlines())]
    n = len(points)
    a = [list(row) for row in zip(*points)]
    assert n == 178 and len(a) == 14 and len(SEEDS) == 13
    c = [sum(x)/n for x in a]
    span = [max(x)-min(x) for x in a]
    b = []
    for j,row in enumerate(SEEDS,1):
        v = [F(row.get(i+1,0),10**9) for i in range(n)]
        b.append(correct(a,v,[s/50 if j==k else 0 for k,s in enumerate(span)]))
    need = [sum(map(abs,z)) for z in zip(*b)]
    free = (1-sum(need))/n
    w = correct(a,[z+free for z in need],c)
    assert min(x-y for x,y in zip(w,need)) > 0
    # For all |z_j|<=1, w + sum_j z_j*b_j is a convex weight vector.
    # Its image is c + (span_j*z_j/50)_j in the original measurement units.
    print('PASS  Wine affine rank 13, exact pooled box at 1/50 of each range')
    print('PASS  nominal box at 1/500 after contraction by 1/10')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    check()
