"""Source pins for the original PubChem Tox21 deposits used by the offline reader."""

import hashlib
import json

# Each entry pins the decompressed NCBI bulk CSV, PUG description JSON, assay revision and SID row count.
ASSAY_PINS = {
    720674: (
        "7a932a4cdbec11f39174976974a57fcda0518be722220b464498c05f2aeb2785",
        "8ba26aecee0a72dc399d670d01d8c44d5b469e18c139823fc288019b826ae1d6", "2.2", 10486,
    ),
    720675: (
        "97290525f92d0c6362878119f98ed926eee7c81c4099e1d2f64a2a0dca4b3544",
        "0057524153da4bf51b7378c56666056acccb990f49c39e4591d21cb019826bc2", "2.2", 10486,
    ),
    720678: (
        "01140653fbdb538a95369a6c2d62dde659353123137cef614b1b95e4673cf1e4",
        "368f4ca60a0572e7d030fa9ee01741fa098998d3871a11ac00f2c116159b99cf", "2.1", 10486,
    ),
    720679: (
        "36a48e1c88758c8967ea7cddd98a031a340d518cca73794e760a8bff4b07277d",
        "74b4544feafe83de311a085590d97841e0b66d1b52c708dc872a2af09a4cf8fe", "2.1", 10486,
    ),
    720680: (
        "c27c6c46172c0b24449cce8a6cf6827b11ba7027d569227e531d0ba7b7c99d5a",
        "ac78aa0ae8913cf529adc6b48889e9796277de8c75a8769f7973efd72d3068bd", "2.1", 10486,
    ),
    720681: (
        "74a77952d3d16a55a835e37e792d526f055853c7616ae236f2f993682de6a138",
        "c4494ed5e6446c3a39c148e30f20b0659722a9f752ce34f1b610ef07b44cafa7", "2.1", 10486,
    ),
    720682: (
        "63147ae56730f37e32b974e01da43f1ad29532ca654d0ca392e02c8b796dc930",
        "6d29ac0fd622f2e4e67a1c2bc12a49f0629fc00f25e28b25ed9d10f67ad59d0e", "2.1", 10486,
    ),
    720683: (
        "835efe278462c97e39d6bc09d89ae65c744e21265ecc11549f4aa69c3d476c70",
        "a308a53bb87c6fdc41b9f83f8eecfc34f53005f7a7f86703adf4e7615d4991a1", "2.1", 10486,
    ),
    720684: (
        "a8218bc5b975596e043cb953d00dc30eab0a69ad81da586e5b03350ae0b2d5d5",
        "3d060bfec5a95d2072a9c9b584fd0661ac361cf67788f2a0e4a28ee59ad5551e", "2.1", 10486,
    ),
    720685: (
        "f9e4556f3042c5fb1e9021ca02bd4937a7e02507253c75ff709722d6f4981636",
        "236b91335aabbdfd0189bbf57b3fc33eb99db9c9c49c43e7b0482addf3c7de11", "2.1", 10486,
    ),
    720686: (
        "0be3b0c6905fc094e0f8f5775113f08b12015bc0df2931a59a32424dc0c7a908",
        "263105aee6e4eb9224937ee292b1d45f96af5d8d21b9f42dabd0114456c2c07e", "2.1", 10486,
    ),
    720687: (
        "fe087cbd1dfd56241e65bb6bd9b25fbabd288a96fcbf706d07365b18d31203c2",
        "a4fea8de738cb5db781bf4ce578bf1f3bc2fe73346e1b5499bf3d11fc5143d37", "2.2", 10486,
    ),
    1224835: (
        "6b1fdd88a87ae09580d89c66be6506f35aa0f9162379bd555c131c3a00e9ad57",
        "c5ce0cae712f26f72ffc97c60bb7e21d7885aa354a7b0b5937b9f0a3c39fb048", "1.1", 9667,
    ),
}

# All ordered SID records, with generated molfile export timestamps and line endings normalized.
SUBSTANCE_SHA256 = "5ef80116dcaa4cf1169c08a67121eacf67f66a140c7d43b17cfaacb681827b24"
RELEASE = hashlib.sha256(json.dumps(
    [sorted(ASSAY_PINS.items()), SUBSTANCE_SHA256], separators=(",", ":")
).encode("ascii")).hexdigest()

INDEX_CONTENT_SHA256 = {"2025.09.6": "010633a90590eae3256c0e72e5ab5fb0fb3680e4d52c22c6e17bb5749382929b"}
