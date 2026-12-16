# ANARCII numbering

The standalone `anarcii` screen was retired after review of the [archived controls](../../docs/post-generation-method-review.md). A numbering assignment describes whether the program could annotate an input. The control without an assignment was a non-antibody. These observations cannot distinguish a good antibody candidate from a poor one.

The program excludes this screen from new recommendations, all-installed runs and manual selection. Previously recorded readings remain available. The shared numbering provider and its dependent tools remain installed and separate from this decision.

The [retirement registry](../../src/rfproteina/disease/screen_retirement.py) and [regression tests](../../tests/test_disease_screen_retirement.py) track this change. The original numbering implementation is still a shared dependency.
