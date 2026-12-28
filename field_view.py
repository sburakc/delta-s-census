"""Orthographic view of the filter with the field on the horizontal center plane and the element edges in that plane (Fig. 8(a))."""
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.patches import Polygon
from matplotlib.transforms import Affine2D

INK, METAL, WIRE = '#1a1a1a', '#b9bec7', '#79828c'


def field_view(fig, box, data, kind, d, cmap, norm, azimuth=19, elevation=49):
    """x: propagation, y: width, z: height. data: field_cut.npz, kind: 'stop' or 'hp', d: structure of design.json."""
    ax = fig.add_axes(box); ax.set_axis_off()
    w, h = fig.get_size_inches(); ratio = box[3] * h / (box[2] * w)
    a, b, H, X = [float(data[key]) for key in ('a', 'b', 'H', 'X')]
    A, B = np.radians([azimuth, elevation])
    basis = np.array([[np.cos(A), np.sin(A) * np.sin(B)], [-np.sin(A), np.cos(A) * np.sin(B)], [0., np.cos(B)]])

    def pr(*pts): return np.asarray(pts) @ basis

    def line(*pts, col=INK, lw=.4, z=6): ax.plot(*pr(*pts).T, c=col, lw=lw, zorder=z, solid_capstyle='round', solid_joinstyle='round')

    def face(name, extent, axes, t):
        tr = Affine2D.from_values(*basis[axes[0]], *basis[axes[1]], *t)
        ax.imshow(data[f'{kind}_{name}'], origin='lower', cmap=cmap, norm=norm, extent=extent, transform=tr + ax.transData, zorder=3,
                  aspect='auto', interpolation='bilinear', interpolation_stage='data')
        ax.add_collection(LineCollection(data[f'{kind}_{name}_lines'] @ basis, linewidths=.13, colors=INK, zorder=4, capstyle='round', joinstyle='round'))
    face('cut', (-X, X, 0, a), (0, 1), H * basis[2]); face('fr', (-X, X, 0, H), (0, 2), np.zeros(2)); face('end', (0, a, 0, H), (1, 2), -X * basis[0])
    M, Q = -X, X
    line((M, 0, H), (M, a, H), (Q, a, H), (Q, 0, H), (M, 0, H), (M, 0, 0)); line((M, a, H), (M, a, 0), (M, 0, 0), (Q, 0, 0), (Q, 0, H))
    line((M, a, H), (M, a, b), (Q, a, b), (Q, 0, b), (Q, 0, H), col=WIRE); line((Q, a, H), (Q, a, b), col=WIRE)
    walls = np.cumsum([0, *d['cavity_lengths']]) - sum(d['cavity_lengths']) / 2
    for x, (y0, y1, z0, z1) in reversed(list(zip(walls, d['windows']))):      # metal above the plane, with the true iris opening
        assert z0 < H < z1
        ax.add_patch(Polygon(pr((x, 0, H), (x, y0, H), (x, y0, z1), (x, y1, z1), (x, y1, H), (x, a, H), (x, a, b), (x, 0, b)), closed=True, lw=.38, ec=INK, fc=METAL, zorder=7, joinstyle='miter'))
    for x in walls: line((x, a, b), (x, a + .195, b), col=WIRE, lw=.35, z=9)
    for i, (l, r) in enumerate(zip(walls, walls[1:])):
        p1, p2 = pr((l, a + .147, b), (r, a + .147, b))
        ax.annotate('', xy=p2, xytext=p1, arrowprops=dict(arrowstyle='<|-|>', color=INK, shrinkA=0, shrinkB=0, lw=.44, mutation_scale=6.2), zorder=9)
        ax.annotate('$d_%d$' % (1, 2, 1)[i], xy=(p1 + p2) / 2, xytext=(-.4, 2.2), textcoords='offset points', ha='center', va='bottom', zorder=10)
    x0, y0 = pr((M, a, 0))[0, 0], pr((M, 0, 0))[0, 1]; x1, y1 = pr((Q, 0, H))[0, 0], pr((Q, a, b))[0, 1]
    dh = (x1 - x0 + .04) * ratio; yc = (y1 + y0) / 2
    ax.set_xlim(x0 - .02, x1 + .02); ax.set_ylim(yc - dh / 2, yc + dh / 2); ax.set_aspect('equal', adjustable='box')
    return ax, pr(*[((l + r) / 2, 0, 0) for l, r in zip(walls, walls[1:])])
