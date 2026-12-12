"""Exercise the NumPy movie renderer with geometric fixtures and no encoder."""

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest


@pytest.fixture
def movie(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "screening subpackage" / "confrover" / "viz"))
    import viz_movie

    return viz_movie


def _line(n):
    return np.column_stack((np.arange(n, dtype=float) * 3, np.zeros((n, 2))))


def test_profiles_have_round_coils_wide_helices_and_directional_arrows(movie):
    ss = "CCCHHHHCCEEEEEECCC"
    surface, normals, colors = movie.viz_ribbon._surface(_line(len(ss)), ss, np.eye(len(ss), 3))
    width = np.ptp(surface[:, :, 1], axis=1)
    thickness = np.ptp(surface[:, :, 2], axis=1)
    assert width[10] == pytest.approx(thickness[10])
    assert width[50] > 2 * thickness[50]
    assert width[130] > width[110] > width[144]
    assert np.allclose(np.linalg.norm(normals, axis=2), 1)
    np.testing.assert_array_equal(colors[10, 0], [0, 1, 0])


def test_depth_and_antialiasing_do_not_connect_a_gap(movie):
    first = _line(5) - [6, 0, 0]
    second = first[:, [1, 0, 2]] + [0, 0, 5]
    colors = np.repeat([[1.0, 0, 0], [0, 0, 1.0]], 5, axis=0)
    frame = movie.viz_ribbon.draw(np.vstack((first, second)), "C" * 10, colors, np.eye(3), 5, 96, 96, movie.BG)
    assert frame[48, 48, 2] > frame[48, 48, 0]  # The blue tube passes in front.
    assert frame[48, 30, 0] > frame[48, 30, 2]
    np.testing.assert_array_equal(frame[63, 63], [8, 11, 10])


def test_only_solo_frames_use_the_ribbon_and_camera_timing_is_preserved(movie):
    ca = _line(12)
    ca[:, 1] = np.sin(np.arange(len(ca)))
    original = ca.copy()
    ss = "CHHHHCEEEECC"
    settings = {"width": 136, "height": 96, "build_frames": 2, "invert_frames": 0}
    ensemble = SimpleNamespace(ca=np.stack([ca, ca + 1]))
    shaded = movie.Movie(ensemble, ss=ss, **settings)
    trace = movie.Movie(ensemble, **settings)
    assert trace.phase == shaded.phase == (2, 2, 0)
    np.testing.assert_array_equal(shaded.frame(1), trace.frame(1))
    assert not np.array_equal(shaded.frame(2), trace.frame(2))
    single = movie.Movie(SimpleNamespace(ca=ca[None]), ss=ss, **settings)
    single.calibrate(verbose=False)
    first = single.frame(0)
    assert first.shape == (96, 136, 3) and first.dtype == np.uint8
    assert np.count_nonzero(first[:, :, 1] > 40) > 25
    assert not np.array_equal(first, single.frame(12))
    np.testing.assert_array_equal(ca, original)


@pytest.mark.parametrize("flags", [[], ["--no_page"], ["--no_ss"], ["--no_page", "--no_ss"]])
def test_movie_shares_page_assignment_and_honors_flags(movie, monkeypatch, tmp_path, flags):
    import visualize_ensemble as cli
    from viz_ensembles import Ensemble

    ens = Ensemble(_line(10)[None], "fixture", ["1"], backbone={})
    votes, result = [], []

    def assignment(backbone, n_vote):
        assert backbone is ens.backbone
        votes.append(n_vote)
        return {"ss": "CCHHHHEEEC", "agreement": [1.0] * 10, "n_conformers": 1}

    def capture(ensemble, out, *, ss, assign_ss, ss_votes, **kwargs):
        result.append(movie.Movie(ensemble, ss=ss, assign_ss=assign_ss, ss_votes=ss_votes).ss)
        out.touch()  # The CLI reports the encoder's output size.
        return out

    monkeypatch.setattr(cli.ensembles, "load", lambda *args, **kwargs: ens)
    monkeypatch.setattr(movie.dssp, "consensus", assignment)
    monkeypatch.setattr(movie, "render", capture)
    assert cli.main(["fixture", "--out", str(tmp_path), "--movie", "--ss_votes", "7", *flags]) == 0
    assert votes == ([] if "--no_ss" in flags else [7])
    assert result == [None if "--no_ss" in flags else "CCHHHHEEEC"]
