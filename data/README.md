# data/

Only the scripts and the two ZINC recipe inputs (`zinc/tranche_index.tsv`, `zinc/sample_p.json`; no compound identifiers) are part of the repository. Files over 3 MB present on the research machine are listed below with how they are
made; smaller derived files come from the same scripts. Binary outputs depend on library versions (RDKit 2026.03.6), so checksums identify the files used for the
paper and need not match a rebuild byte for byte. Scripts: `data/scripts/` (see its README for licences).

## `chembl36/chunks*`

ChEMBL 36 molecules as RDKit binaries: `python data/scripts/prepare_chembl.py --out data/chembl36` (downloads ChEMBL 36; CC BY-SA 3.0)

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/chunks/chunk_000.pkl` | 111947253 | `3bd92b7f13d7c06c78f6121d51f33afb02c540a52a6e62984bb2fb9faa6145e8` |
| `chembl36/chunks/chunk_001.pkl` | 117677149 | `516bfe444887e3077432dacce22028ed9f74c52f39e1b0d955e20c70c67db85c` |
| `chembl36/chunks/chunk_002.pkl` | 119870558 | `dd91812b815866813c96e416b366591f0b6c2895b015268e295021a460d27286` |
| `chembl36/chunks/chunk_003.pkl` | 125501701 | `b5ddc3146a06119afc06702a81b9f3a9bc51efee58a3704eaa1da28da611e1b0` |
| `chembl36/chunks/chunk_004.pkl` | 104523351 | `6fb0a39a743721ff8087b000b7a9f4a20ef99ba6233bf937d8361d5b7e0eaf6f` |
| `chembl36/chunks/chunk_005.pkl` | 118864416 | `f3341b9573720bbcfd035fa949c2dcd373b7b12504354ff0882112639d44b846` |
| `chembl36/chunks/chunk_006.pkl` | 122835210 | `41200eb86cc636bce96a5690ab20aabf3a11a78e2dc8e3fe66f47fed62d7336b` |
| `chembl36/chunks/chunk_007.pkl` | 115769588 | `8209a00d8277ae56462ae42d24b9e1bac6c27b816b2147863e1928d94d7341ad` |
| `chembl36/chunks/chunk_008.pkl` | 120638469 | `e67beb7521dd1c54cf872fe1f0db43276d183fbd742efaee0d9b1c5b4a478009` |
| `chembl36/chunks/chunk_009.pkl` | 108950963 | `3d5750fde69fa7d8fb8986aac6c70daac5d62c3ad1eb33ae0d3c1f19d54667de` |
| `chembl36/chunks/chunk_010.pkl` | 126209669 | `271d6b9ec0e0e5b212b7317710b7721d91251dfabab3dc052457d4acf44e3644` |
| `chembl36/chunks/chunk_011.pkl` | 53403207 | `a31d175fb3d183ba4aaadeea328ff7605c4a4ac553f3ec2dfc3755eff0b55c53` |

## `chembl36/packed*`

packed corpora (.cspk) of ChEMBL 36 / its seeded samples: `experiments/exp-002/pack_all.py`, `experiments/exp-003/pack_all.py` (after the chunks)

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/packed/chunk_000_W1.cspk` | 442623824 | `a2969c7aaff1a28aae4e6f68480ee4112c9e55c323e75385d76949250f6f1117` |
| `chembl36/packed/chunk_000_W2.cspk` | 27503344 | `71e9d43278f68f8c016a2d243b9ea1b107861976bf8dad1bf2b6097ffd336684` |
| `chembl36/packed/chunk_001_W1.cspk` | 452471984 | `f082c468da0f76b4b0a014045f3bb6467dd085924bd3797a590b50202d663069` |
| `chembl36/packed/chunk_001_W2.cspk` | 58543488 | `0567f582bb231b3f0b677c87315e7fccd2e268492d26b3f149c46f2d3df7e8aa` |
| `chembl36/packed/chunk_002_W1.cspk` | 454301856 | `b48b2a0729529e538b499945cfc7790ab18e3a83a64c9794035eaf69c047b27e` |
| `chembl36/packed/chunk_002_W2.cspk` | 55544128 | `0af03c62124131afe404cc4c4aa1110cc47e8f6a920b59f3111ceec5e799c88e` |
| `chembl36/packed/chunk_003_W1.cspk` | 445562480 | `bc9e71764d9829d8d37551e81f1f61402d7fb1d7f040ed3cb95f8211e3941416` |
| `chembl36/packed/chunk_003_W2.cspk` | 101093424 | `bf3b4c366251521923428dddbb8331b2cc8d1f4e42ac94f3e5d719e77d2b26b6` |
| `chembl36/packed/chunk_004_W1.cspk` | 414467808 | `e20eddb06eb3c6696537b423039147d54e724b5d0ef784bfa721f0e2be74230d` |
| `chembl36/packed/chunk_004_W2.cspk` | 17157328 | `4b9063d647fa1222a4c21739306d92d6f08c858085652f4b108d24a5cbe8e1d1` |
| `chembl36/packed/chunk_005_W1.cspk` | 454468672 | `477b67a771783e7ffaccc7107b5f1759648927672173e60b4dbdedf9cff8ff54` |
| `chembl36/packed/chunk_005_W2.cspk` | 52380928 | `9d1a14df32251fb9227c71cecaa08468fa2c01fe5dacd150d6ae704043421d27` |
| `chembl36/packed/chunk_006_W1.cspk` | 514808640 | `3db7910203c70d9d7d070ff7b429212c331384212b795cc2aa5538a3fe172ce8` |
| `chembl36/packed/chunk_006_W2.cspk` | 12980704 | `262e163b5066107dc7398ebc1fd08ea88f6010af3d0a21b7c8dadff03273a153` |
| `chembl36/packed/chunk_007_W1.cspk` | 472439824 | `ab3d7f570ceac6f632d889f580748e44a1b989ba82c9713895bd0b8521bf8d6e` |
| `chembl36/packed/chunk_007_W2.cspk` | 14790368 | `a03a419d3eadfbf9993aa9be7c587736a9cf46eae1824c6dba4d61a58a2fd92c` |
| `chembl36/packed/chunk_008_W1.cspk` | 450774000 | `9dd09d13d64b4862faa2ffe3545e5186f8eb984e74a96eb76910e818aa0a850e` |
| `chembl36/packed/chunk_008_W2.cspk` | 62560784 | `a1a9a0e66a538442c9aeaa9f2137d6f7529d3e0c9df7f32047f05378afeee753` |
| `chembl36/packed/chunk_009_W1.cspk` | 424337280 | `f7b47b4bfeb20094ba263746efcf75d3c23efb00e08ca925f089140895a9f2c0` |
| `chembl36/packed/chunk_009_W2.cspk` | 33865456 | `8aebc52f680648179c31ca007f0b01e858ae2fccdb17180dd72bcdf424e8ca21` |
| `chembl36/packed/chunk_010_W1.cspk` | 491069440 | `a25c3d9159d912ea87340e792f83c86fc49711fa75091d60d715771b956620a1` |
| `chembl36/packed/chunk_010_W2.cspk` | 35344560 | `ab590d40b13f3fdf754fec75a605a113d4032a8913fb93348ec73854131d2f7f` |
| `chembl36/packed/chunk_011_W1.cspk` | 198720992 | `f22370830558b5227780257ccca6e0f1e69ca07239ea78a8996af5666e519621` |
| `chembl36/packed/chunk_011_W2.cspk` | 28426080 | `f1d00affff70724629658b0bee0c567ef6ae3ec44a562549b5a4b64146e46321` |
| `chembl36/packed256/chunk_000_W1.cspk` | 442623824 | `a2969c7aaff1a28aae4e6f68480ee4112c9e55c323e75385d76949250f6f1117` |
| `chembl36/packed256/chunk_000_W2.cspk` | 27503344 | `71e9d43278f68f8c016a2d243b9ea1b107861976bf8dad1bf2b6097ffd336684` |
| `chembl36/packed256/chunk_000_W4.cspk` | 37505824 | `2b52538925f42c1cea58ac532780e2c4b2d29683c8c6d7917a3bcc86b9acb021` |
| `chembl36/packed256/chunk_001_W1.cspk` | 452471984 | `f082c468da0f76b4b0a014045f3bb6467dd085924bd3797a590b50202d663069` |
| `chembl36/packed256/chunk_001_W2.cspk` | 58543488 | `0567f582bb231b3f0b677c87315e7fccd2e268492d26b3f149c46f2d3df7e8aa` |
| `chembl36/packed256/chunk_001_W4.cspk` | 44999728 | `7ec1bb55a57c10644d62282a5e3845df40ff8c911fe2a9e347f426397834a34b` |
| `chembl36/packed256/chunk_002_W1.cspk` | 454301856 | `b48b2a0729529e538b499945cfc7790ab18e3a83a64c9794035eaf69c047b27e` |
| `chembl36/packed256/chunk_002_W2.cspk` | 55544128 | `0af03c62124131afe404cc4c4aa1110cc47e8f6a920b59f3111ceec5e799c88e` |
| `chembl36/packed256/chunk_002_W4.cspk` | 53070096 | `b6ded90d00d1ca436badab372845b1e54d0e30f2935aac45db7bdda2573d4396` |
| `chembl36/packed256/chunk_003_W1.cspk` | 445562480 | `bc9e71764d9829d8d37551e81f1f61402d7fb1d7f040ed3cb95f8211e3941416` |
| `chembl36/packed256/chunk_003_W2.cspk` | 101093424 | `bf3b4c366251521923428dddbb8331b2cc8d1f4e42ac94f3e5d719e77d2b26b6` |
| `chembl36/packed256/chunk_003_W4.cspk` | 86473504 | `4276fdf75275fda4a57aa014d1fe192448a3ab1b1ea68f0b3b95d47c4e67144c` |
| `chembl36/packed256/chunk_004_W1.cspk` | 414467808 | `e20eddb06eb3c6696537b423039147d54e724b5d0ef784bfa721f0e2be74230d` |
| `chembl36/packed256/chunk_004_W2.cspk` | 17157328 | `4b9063d647fa1222a4c21739306d92d6f08c858085652f4b108d24a5cbe8e1d1` |
| `chembl36/packed256/chunk_004_W4.cspk` | 16136096 | `f571e7ab7983ab840179bfacfffab0f37c7e46a2796a241b501f18d4fe6aa539` |
| `chembl36/packed256/chunk_005_W1.cspk` | 454468672 | `477b67a771783e7ffaccc7107b5f1759648927672173e60b4dbdedf9cff8ff54` |
| `chembl36/packed256/chunk_005_W2.cspk` | 52380928 | `9d1a14df32251fb9227c71cecaa08468fa2c01fe5dacd150d6ae704043421d27` |
| `chembl36/packed256/chunk_005_W4.cspk` | 40461504 | `49c73ee09f9c9883815e62607e7bdfab3b27ba84acd3c67ba2f6d5b1e061cacf` |
| `chembl36/packed256/chunk_006_W1.cspk` | 514808640 | `3db7910203c70d9d7d070ff7b429212c331384212b795cc2aa5538a3fe172ce8` |
| `chembl36/packed256/chunk_006_W2.cspk` | 12980704 | `262e163b5066107dc7398ebc1fd08ea88f6010af3d0a21b7c8dadff03273a153` |
| `chembl36/packed256/chunk_007_W1.cspk` | 472439824 | `ab3d7f570ceac6f632d889f580748e44a1b989ba82c9713895bd0b8521bf8d6e` |
| `chembl36/packed256/chunk_007_W2.cspk` | 14790368 | `a03a419d3eadfbf9993aa9be7c587736a9cf46eae1824c6dba4d61a58a2fd92c` |
| `chembl36/packed256/chunk_007_W4.cspk` | 15832800 | `bb533981a3fe9d96560ac75e67de19455e5596ceaad714ddbf3d3ef47c2dfaf8` |
| `chembl36/packed256/chunk_008_W1.cspk` | 450774000 | `9dd09d13d64b4862faa2ffe3545e5186f8eb984e74a96eb76910e818aa0a850e` |
| `chembl36/packed256/chunk_008_W2.cspk` | 62560784 | `a1a9a0e66a538442c9aeaa9f2137d6f7529d3e0c9df7f32047f05378afeee753` |
| `chembl36/packed256/chunk_008_W4.cspk` | 45904208 | `af43c2f31f0915480d88a8c234522927a016188f93a0c1c5572aeaa0eb4ec409` |
| `chembl36/packed256/chunk_009_W1.cspk` | 424337280 | `f7b47b4bfeb20094ba263746efcf75d3c23efb00e08ca925f089140895a9f2c0` |
| `chembl36/packed256/chunk_009_W2.cspk` | 33865456 | `8aebc52f680648179c31ca007f0b01e858ae2fccdb17180dd72bcdf424e8ca21` |
| `chembl36/packed256/chunk_009_W4.cspk` | 24759056 | `e5f95ddcec0a4a7af33af794e29fe4283fb4060e65c22bff15271620f4d27827` |
| `chembl36/packed256/chunk_010_W1.cspk` | 491069440 | `a25c3d9159d912ea87340e792f83c86fc49711fa75091d60d715771b956620a1` |
| `chembl36/packed256/chunk_010_W2.cspk` | 35344560 | `ab590d40b13f3fdf754fec75a605a113d4032a8913fb93348ec73854131d2f7f` |
| `chembl36/packed256/chunk_010_W4.cspk` | 63334768 | `c47205bbe4340d7d0c601df1c2d6f07bd11824f1305c142201cf375fc9442df3` |
| `chembl36/packed256/chunk_011_W1.cspk` | 198720992 | `f22370830558b5227780257ccca6e0f1e69ca07239ea78a8996af5666e519621` |
| `chembl36/packed256/chunk_011_W2.cspk` | 28426080 | `f1d00affff70724629658b0bee0c567ef6ae3ec44a562549b5a4b64146e46321` |
| `chembl36/packed256/chunk_011_W4.cspk` | 29203232 | `3206d867ba8c953be17e0cf69ce5c4ddc9c5560afb03143c9bd98a38e683f1bb` |
| `chembl36/packed256_100k/chunk_000_W1.cspk` | 15502464 | `94794b3c772096c273ed010c3e219753b37276988cbfadb610af98a97a76f66e` |
| `chembl36/packed256_100k/chunk_001_W1.cspk` | 15921168 | `3082f94b5b6b708371e14dd5226db84bf843fe9cbb80ad066c4a48bd3e85a024` |
| `chembl36/packed256_100k/chunk_002_W1.cspk` | 15605408 | `edf192dff6773f4a3878e66caa94b3c1351fecc50ca749b5fc2cd246fb308de5` |
| `chembl36/packed256_100k/chunk_003_W1.cspk` | 15373968 | `60bbdbab185ab1667932f53d56d54fd958d2c322b75b5b397f8608ff0fbd2926` |
| `chembl36/packed256_100k/chunk_003_W2.cspk` | 3769568 | `9c806560e7f06aa3fdd96e9ce3d1acddaf54f5e71fb37cc76a9718df4bfaec4e` |
| `chembl36/packed256_100k/chunk_003_W4.cspk` | 3171600 | `d8c45068908f65559fae3288d02b442d6a601b20fa26010d301debc3e31bf7ec` |
| `chembl36/packed256_100k/chunk_004_W1.cspk` | 14627232 | `d838582caba50062f0411642cbe81e471139c57e3510517e00b893ff954d325e` |
| `chembl36/packed256_100k/chunk_005_W1.cspk` | 15890912 | `29b1a4e56e11fc1f04d2e5bd737f5d55285a720a2aeacc65e4cfbf3ed0d98550` |
| `chembl36/packed256_100k/chunk_006_W1.cspk` | 18049920 | `2b1a9fffd83d0f91e1a06aaf6321c5090ef6216bab355986ff6fa2bc331e582e` |
| `chembl36/packed256_100k/chunk_007_W1.cspk` | 16690144 | `4d1656a0a6fa5e0013b1f03d3bd8a4b4de00f7d43e617b0cef46003ae1f12987` |
| `chembl36/packed256_100k/chunk_008_W1.cspk` | 15886400 | `90f4a72c5eb0e7d19fff018f6ed43ddb573695b21741047c83f0cb98fa9fd0ac` |
| `chembl36/packed256_100k/chunk_009_W1.cspk` | 14840736 | `2ae6ec2e7617774fc7deb3c3d386a44933542c74a26520092b35597ab4f5f7df` |
| `chembl36/packed256_100k/chunk_010_W1.cspk` | 16966064 | `fc7f915b3a35c667cf19d4c3841d67ed8aa11756f87c98fe17c12305adbf621e` |
| `chembl36/packed256_100k/chunk_011_W1.cspk` | 7072064 | `c2b066276b430cd27a6ba62443b314dffe78402f4f1182ad0f0367f7d434fde0` |
| `chembl36/packed256_seed1/chunk_000_W1.cspk` | 15577888 | `eeb38c701abba8190615be0590df23fa10aaab76dfb515b62b025c0f2564270b` |
| `chembl36/packed256_seed1/chunk_001_W1.cspk` | 16047232 | `8efa4a74c1772a13fa6d9265a9e98f8328bfd9733d33293e54130059c0e1e3a2` |
| `chembl36/packed256_seed1/chunk_002_W1.cspk` | 15856512 | `e763dac611bb23e79de157a05d77a67743b07bf158d0da5d62623c7d52d64b2c` |
| `chembl36/packed256_seed1/chunk_003_W1.cspk` | 15413648 | `b21a3b3c3a4fdbe1702fb6e67c6ba2ab13ec001abd56927b7e1aefca698cd61b` |
| `chembl36/packed256_seed1/chunk_003_W2.cspk` | 3926496 | `8a05d3f4d6c84b855002c3d8d79108b9a8838a9a38d3f2b32c77b3a06e828817` |
| `chembl36/packed256_seed1/chunk_004_W1.cspk` | 14501248 | `ab76b4f14d32102c1beb509b77f8e89f9fd0bf67dcc79ffb92139c0f57fd9558` |
| `chembl36/packed256_seed1/chunk_005_W1.cspk` | 16022272 | `6c5d4d8683e2b0d1439b3916a580afd1a3e777de93640acd5089a863685b3835` |
| `chembl36/packed256_seed1/chunk_006_W1.cspk` | 17904912 | `af6d7771dba8a51f04b4a454366e5628417df52478365827580eecf5845910ee` |
| `chembl36/packed256_seed1/chunk_007_W1.cspk` | 16567680 | `eab78b7a7b54f702567b215b6da3c8c260317924b89aa3fede93b5119fe06da0` |
| `chembl36/packed256_seed1/chunk_008_W1.cspk` | 15733520 | `876b308af7e774074e7c4ccefce1943506666cd8dcf5d8e04e090d31c0d5329c` |
| `chembl36/packed256_seed1/chunk_009_W1.cspk` | 14692224 | `308d6aa727464168fa1bd4af7c9fc7b2db7ade0705f26a5cf5d1a716a31ec614` |
| `chembl36/packed256_seed1/chunk_010_W1.cspk` | 17432080 | `0232721e458581d10fc456abf8d362929e030430c0d451a6a5c7408cc14c5457` |
| `chembl36/packed256_seed1/chunk_011_W1.cspk` | 6795776 | `19eb6e64cdc809e75853d2fdb9e34705265ac2a92354131595fa4c2489cb4e66` |
| `chembl36/packed_100k/chunk_000_W1.cspk` | 15502464 | `94794b3c772096c273ed010c3e219753b37276988cbfadb610af98a97a76f66e` |
| `chembl36/packed_100k/chunk_001_W1.cspk` | 15921168 | `3082f94b5b6b708371e14dd5226db84bf843fe9cbb80ad066c4a48bd3e85a024` |
| `chembl36/packed_100k/chunk_002_W1.cspk` | 15605408 | `edf192dff6773f4a3878e66caa94b3c1351fecc50ca749b5fc2cd246fb308de5` |
| `chembl36/packed_100k/chunk_003_W1.cspk` | 15373968 | `60bbdbab185ab1667932f53d56d54fd958d2c322b75b5b397f8608ff0fbd2926` |
| `chembl36/packed_100k/chunk_003_W2.cspk` | 3769568 | `9c806560e7f06aa3fdd96e9ce3d1acddaf54f5e71fb37cc76a9718df4bfaec4e` |
| `chembl36/packed_100k/chunk_004_W1.cspk` | 14627232 | `d838582caba50062f0411642cbe81e471139c57e3510517e00b893ff954d325e` |
| `chembl36/packed_100k/chunk_005_W1.cspk` | 15890912 | `29b1a4e56e11fc1f04d2e5bd737f5d55285a720a2aeacc65e4cfbf3ed0d98550` |
| `chembl36/packed_100k/chunk_006_W1.cspk` | 18049920 | `2b1a9fffd83d0f91e1a06aaf6321c5090ef6216bab355986ff6fa2bc331e582e` |
| `chembl36/packed_100k/chunk_007_W1.cspk` | 16690144 | `4d1656a0a6fa5e0013b1f03d3bd8a4b4de00f7d43e617b0cef46003ae1f12987` |
| `chembl36/packed_100k/chunk_008_W1.cspk` | 15886400 | `90f4a72c5eb0e7d19fff018f6ed43ddb573695b21741047c83f0cb98fa9fd0ac` |
| `chembl36/packed_100k/chunk_009_W1.cspk` | 14840736 | `2ae6ec2e7617774fc7deb3c3d386a44933542c74a26520092b35597ab4f5f7df` |
| `chembl36/packed_100k/chunk_010_W1.cspk` | 16966064 | `fc7f915b3a35c667cf19d4c3841d67ed8aa11756f87c98fe17c12305adbf621e` |
| `chembl36/packed_100k/chunk_011_W1.cspk` | 7072064 | `c2b066276b430cd27a6ba62443b314dffe78402f4f1182ad0f0367f7d434fde0` |

## `chembl36/p3_100k*`

packed 100k sample used by the fuzz runs: `experiments/exp-004/fuzz_run.py`, `fuzz_gpu.py`

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/p3_100k/chunk_000_W1.cspk` | 15502464 | `94794b3c772096c273ed010c3e219753b37276988cbfadb610af98a97a76f66e` |
| `chembl36/p3_100k/chunk_001_W1.cspk` | 15921168 | `3082f94b5b6b708371e14dd5226db84bf843fe9cbb80ad066c4a48bd3e85a024` |
| `chembl36/p3_100k/chunk_002_W1.cspk` | 15605408 | `edf192dff6773f4a3878e66caa94b3c1351fecc50ca749b5fc2cd246fb308de5` |
| `chembl36/p3_100k/chunk_003_W1.cspk` | 15373968 | `60bbdbab185ab1667932f53d56d54fd958d2c322b75b5b397f8608ff0fbd2926` |
| `chembl36/p3_100k/chunk_003_W2.cspk` | 3769568 | `9c806560e7f06aa3fdd96e9ce3d1acddaf54f5e71fb37cc76a9718df4bfaec4e` |
| `chembl36/p3_100k/chunk_003_W4.cspk` | 3171600 | `d8c45068908f65559fae3288d02b442d6a601b20fa26010d301debc3e31bf7ec` |
| `chembl36/p3_100k/chunk_004_W1.cspk` | 14627232 | `d838582caba50062f0411642cbe81e471139c57e3510517e00b893ff954d325e` |
| `chembl36/p3_100k/chunk_005_W1.cspk` | 15890912 | `29b1a4e56e11fc1f04d2e5bd737f5d55285a720a2aeacc65e4cfbf3ed0d98550` |
| `chembl36/p3_100k/chunk_006_W1.cspk` | 18049920 | `2b1a9fffd83d0f91e1a06aaf6321c5090ef6216bab355986ff6fa2bc331e582e` |
| `chembl36/p3_100k/chunk_007_W1.cspk` | 16690144 | `4d1656a0a6fa5e0013b1f03d3bd8a4b4de00f7d43e617b0cef46003ae1f12987` |
| `chembl36/p3_100k/chunk_008_W1.cspk` | 15886400 | `90f4a72c5eb0e7d19fff018f6ed43ddb573695b21741047c83f0cb98fa9fd0ac` |
| `chembl36/p3_100k/chunk_009_W1.cspk` | 14840736 | `2ae6ec2e7617774fc7deb3c3d386a44933542c74a26520092b35597ab4f5f7df` |
| `chembl36/p3_100k/chunk_010_W1.cspk` | 16966064 | `fc7f915b3a35c667cf19d4c3841d67ed8aa11756f87c98fe17c12305adbf621e` |
| `chembl36/p3_100k/chunk_011_W1.cspk` | 7072064 | `c2b066276b430cd27a6ba62443b314dffe78402f4f1182ad0f0367f7d434fde0` |

## `chembl36/e4*`

edge-case / metamorphic variants: `experiments/exp-004/e4_make.py`, `experiments/exp-004/edge_set.py`

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/e4/hits_v0_c2.npz` | 102590098 | `153aa14ccb2d033210eabe6c9e0662182a2b7c83e7ca77ae401f3ed812e794fb` |
| `chembl36/e4/hits_v0_d2.npz` | 102590098 | `153aa14ccb2d033210eabe6c9e0662182a2b7c83e7ca77ae401f3ed812e794fb` |
| `chembl36/e4/hits_v1_c2.npz` | 102590178 | `163632ed57b2b60888da3fc657bee5aac01ce756b89a3cb46302b4f4de784d4d` |
| `chembl36/e4/hits_v1_d2.npz` | 102590178 | `163632ed57b2b60888da3fc657bee5aac01ce756b89a3cb46302b4f4de784d4d` |
| `chembl36/e4/hits_v2_c2.npz` | 102590178 | `163632ed57b2b60888da3fc657bee5aac01ce756b89a3cb46302b4f4de784d4d` |
| `chembl36/e4/hits_v2_d2.npz` | 102590178 | `163632ed57b2b60888da3fc657bee5aac01ce756b89a3cb46302b4f4de784d4d` |
| `chembl36/e4/hits_v3_c2.npz` | 102590098 | `153aa14ccb2d033210eabe6c9e0662182a2b7c83e7ca77ae401f3ed812e794fb` |
| `chembl36/e4/hits_v3_d2.npz` | 102590098 | `153aa14ccb2d033210eabe6c9e0662182a2b7c83e7ca77ae401f3ed812e794fb` |
| `chembl36/e4/sel_idx.npy` | 8000128 | `b3a00b7b9cce2609cd50c04b002ca0390d8b3e4aa649c9a037cbc75ee67df5d8` |
| `chembl36/e4/v0/blobs.bin` | 450113126 | `85d2b5adfd504669f6c0834ea33bf5cc89758341106891668afef72332e12fa6` |
| `chembl36/e4/v0/blobs.off.npy` | 8000136 | `e7a9482392ca9840be2eb49a8f5152e10da1233995c737e2135ede522055c2d5` |
| `chembl36/e4/v0/chunks/chunk_000.pkl` | 112717623 | `c195dc30471eb107cbd777743cbd792045c677d40a9bcb276fcd55f6e3b139c3` |
| `chembl36/e4/v0/chunks/chunk_001.pkl` | 112773690 | `5cb307d7be3a1671e19428b49644dab1c1828170a4db41cfc11f09c768863301` |
| `chembl36/e4/v0/chunks/chunk_002.pkl` | 115577008 | `27493b16dd51eec7e172b7dfe3a5034b69cbb6a3253413421a63ff86adcbb18c` |
| `chembl36/e4/v0/chunks/chunk_003.pkl` | 116987944 | `ab69d1e09f2da7c1320720a31e8dbe2f23ea85c02252e0d7d67607c2e85300bf` |
| `chembl36/e4/v0/packed/chunk_000_W1.cspk` | 449553808 | `5e9594c3ddf83e3f303202f1ed26c2954abdf6759cfddfdfe491b0f8ddaed860` |
| `chembl36/e4/v0/packed/chunk_000_W2.cspk` | 45573504 | `b035858925b90e88f0f67d8daef5eb1f120bd536e47f67f70f4ac0de72fa3e5a` |
| `chembl36/e4/v0/packed/chunk_000_W4.cspk` | 44838416 | `24d4723a6e5ec1fbcc9f877062d66519c60f08986e4522c93259196772a4fd5e` |
| `chembl36/e4/v0/packed/chunk_001_W1.cspk` | 435477328 | `ea5e5fe12f7e6041b160d2450eaeb4ed21f8fed9a5f7d9b95bbcca61484a3826` |
| `chembl36/e4/v0/packed/chunk_001_W2.cspk` | 57904400 | `acd4880f8a3c33e26236e5be44772f039265d8c7bac7b4ab3324a9ed22774778` |
| `chembl36/e4/v0/packed/chunk_001_W4.cspk` | 48617456 | `a452e8fdc6050a670871fc51e779e62fff85c47c2ebf6c61067c79bada0f6e05` |
| `chembl36/e4/v0/packed/chunk_002_W1.cspk` | 481756512 | `6f47bdf131e9e8cb26dbc880ecdfea0933ea3abeefd0bb1bf70dd4938a6acb91` |
| `chembl36/e4/v0/packed/chunk_002_W2.cspk` | 21980496 | `83bcc6c7a099ab931ff2523abcaa89e5878443c9043b8906d0a2aa9a2f918700` |
| `chembl36/e4/v0/packed/chunk_002_W4.cspk` | 18394240 | `f2ca4f78f1e5cae396fba5d86d03bb512d6201a5dd125d170efeebb3f80e4dda` |
| `chembl36/e4/v0/packed/chunk_003_W1.cspk` | 461304416 | `fc5f606c7477def38a65f3acd4b841589d333e92c41383fc1d3ae0d892003d58` |
| `chembl36/e4/v0/packed/chunk_003_W2.cspk` | 48256704 | `12efef0a34007b02789d5e0568b59e3d18962617f72065fe5c66e22791e69899` |
| `chembl36/e4/v0/packed/chunk_003_W4.cspk` | 50439008 | `de674b47e76d5a025ce7ee1359a6361fcf68335e2f4e7ebb82f498259b6b494e` |
| `chembl36/e4/v1/blobs.bin` | 450106735 | `40ba90ec9eab47d1602f758eea5f324ada4639e7dd43f7f5bcaffd44081b0dba` |
| `chembl36/e4/v1/blobs.off.npy` | 8000136 | `4b80afb640ea726c9506085a894c17c53b31f70acb8c321ba05da57373584838` |
| `chembl36/e4/v1/chunks/chunk_000.pkl` | 112716785 | `5014fe60b5af60c5083bab757f8f51efe0721ea7948306b6c2eab7374db149e5` |
| `chembl36/e4/v1/chunks/chunk_001.pkl` | 112771379 | `147f433ea71d83d55f81e492dd42b9e63abc04b540b6277d5746b9addac2998f` |
| `chembl36/e4/v1/chunks/chunk_002.pkl` | 115576632 | `a3fae584c28c33773e9802ccd8c66787703170efe3c70aa71db4e594a3c04130` |
| `chembl36/e4/v1/chunks/chunk_003.pkl` | 116985078 | `9518c83894f89f65ea47e14d48b8f791f347b58bb58641395185dee5d3b8db8b` |
| `chembl36/e4/v1/packed/chunk_000_W1.cspk` | 449553808 | `5a174787d568504dacb1670717fb8fb945a4e079d55661e29062cb40b622c6b7` |
| `chembl36/e4/v1/packed/chunk_000_W2.cspk` | 45573504 | `d8539ef8146d5061cfa108c1e25b2de57b439bb4b9d64693022052aa04dece62` |
| `chembl36/e4/v1/packed/chunk_000_W4.cspk` | 44838416 | `d8971b62144c96c2737a163af142374e6378eb5bc47911c1445cbd4903f70dd8` |
| `chembl36/e4/v1/packed/chunk_001_W1.cspk` | 435477328 | `f4deb285f3bd289348bc596312e7f1cd3d0e174381064a5055516b5724d3599c` |
| `chembl36/e4/v1/packed/chunk_001_W2.cspk` | 57904400 | `c0742fb24f67d452f42a173ab1428fbec0fb850703f2e610cea54e9bef7f904a` |
| `chembl36/e4/v1/packed/chunk_001_W4.cspk` | 48617456 | `9bb5093069b37ef2f7f31a6f0723da46c130494882b98555f66eb2617bec0e9f` |
| `chembl36/e4/v1/packed/chunk_002_W1.cspk` | 481756512 | `7338104ec2de81515afb9ac26853050cf0f0159eb917a41cee43d90125fee3df` |
| `chembl36/e4/v1/packed/chunk_002_W2.cspk` | 21980496 | `4519beacd0817328e63bf0b61e588f950639bd7e691cbc1e06d5f6ace29fdab9` |
| `chembl36/e4/v1/packed/chunk_002_W4.cspk` | 18394240 | `98f07864683733cff65a2bdbd961af47afb3edaaf84cef2e2b5f7fc5a794604f` |
| `chembl36/e4/v1/packed/chunk_003_W1.cspk` | 461304416 | `d9e18e1789d83b72d8b000a04a0757a5206e81e7a92e6497694600b8ce0b807d` |
| `chembl36/e4/v1/packed/chunk_003_W2.cspk` | 48256704 | `525909cdcee997f29a85de7c4717f347cb8c57353a38f304fc4db36775cc760c` |
| `chembl36/e4/v1/packed/chunk_003_W4.cspk` | 50439008 | `657eadfabbaa11b192a397256200c165c0028812cd2ea72f1cda5f0100585561` |
| `chembl36/e4/v2/blobs.bin` | 450106735 | `40ba90ec9eab47d1602f758eea5f324ada4639e7dd43f7f5bcaffd44081b0dba` |
| `chembl36/e4/v2/blobs.off.npy` | 8000136 | `4b80afb640ea726c9506085a894c17c53b31f70acb8c321ba05da57373584838` |
| `chembl36/e4/v2/chunks/chunk_000.pkl` | 112716785 | `5014fe60b5af60c5083bab757f8f51efe0721ea7948306b6c2eab7374db149e5` |
| `chembl36/e4/v2/chunks/chunk_001.pkl` | 112771379 | `147f433ea71d83d55f81e492dd42b9e63abc04b540b6277d5746b9addac2998f` |
| `chembl36/e4/v2/chunks/chunk_002.pkl` | 115576632 | `a3fae584c28c33773e9802ccd8c66787703170efe3c70aa71db4e594a3c04130` |
| `chembl36/e4/v2/chunks/chunk_003.pkl` | 116985078 | `9518c83894f89f65ea47e14d48b8f791f347b58bb58641395185dee5d3b8db8b` |
| `chembl36/e4/v2/packed/chunk_000_W1.cspk` | 449553808 | `5a174787d568504dacb1670717fb8fb945a4e079d55661e29062cb40b622c6b7` |
| `chembl36/e4/v2/packed/chunk_000_W2.cspk` | 45573504 | `d8539ef8146d5061cfa108c1e25b2de57b439bb4b9d64693022052aa04dece62` |
| `chembl36/e4/v2/packed/chunk_000_W4.cspk` | 44838416 | `d8971b62144c96c2737a163af142374e6378eb5bc47911c1445cbd4903f70dd8` |
| `chembl36/e4/v2/packed/chunk_001_W1.cspk` | 435477328 | `f4deb285f3bd289348bc596312e7f1cd3d0e174381064a5055516b5724d3599c` |
| `chembl36/e4/v2/packed/chunk_001_W2.cspk` | 57904400 | `c0742fb24f67d452f42a173ab1428fbec0fb850703f2e610cea54e9bef7f904a` |
| `chembl36/e4/v2/packed/chunk_001_W4.cspk` | 48617456 | `9bb5093069b37ef2f7f31a6f0723da46c130494882b98555f66eb2617bec0e9f` |
| `chembl36/e4/v2/packed/chunk_002_W1.cspk` | 481756512 | `7338104ec2de81515afb9ac26853050cf0f0159eb917a41cee43d90125fee3df` |
| `chembl36/e4/v2/packed/chunk_002_W2.cspk` | 21980496 | `4519beacd0817328e63bf0b61e588f950639bd7e691cbc1e06d5f6ace29fdab9` |
| `chembl36/e4/v2/packed/chunk_002_W4.cspk` | 18394240 | `98f07864683733cff65a2bdbd961af47afb3edaaf84cef2e2b5f7fc5a794604f` |
| `chembl36/e4/v2/packed/chunk_003_W1.cspk` | 461304416 | `d9e18e1789d83b72d8b000a04a0757a5206e81e7a92e6497694600b8ce0b807d` |
| `chembl36/e4/v2/packed/chunk_003_W2.cspk` | 48256704 | `525909cdcee997f29a85de7c4717f347cb8c57353a38f304fc4db36775cc760c` |
| `chembl36/e4/v2/packed/chunk_003_W4.cspk` | 50439008 | `657eadfabbaa11b192a397256200c165c0028812cd2ea72f1cda5f0100585561` |
| `chembl36/e4/v3/blobs.bin` | 450113126 | `d7f1c049bb8140a0cd484af8479b25921c938006237d886605c117e2339993d1` |
| `chembl36/e4/v3/blobs.off.npy` | 8000136 | `e7a9482392ca9840be2eb49a8f5152e10da1233995c737e2135ede522055c2d5` |
| `chembl36/e4/v3/chunks/chunk_000.pkl` | 112717623 | `4e9be0db048bd751b594ff406ad1182eb92b677f53b1682077cb361b20cc6f9f` |
| `chembl36/e4/v3/chunks/chunk_001.pkl` | 112773690 | `cdfc3b870e4fd885cb8744530b2957caa2fd23f8373d664bbc387e15b6f02885` |
| `chembl36/e4/v3/chunks/chunk_002.pkl` | 115577008 | `46aaf979e436c167af9fe9fe3fa7251f3660a9b240a8a03fec10252ccccdf10e` |
| `chembl36/e4/v3/chunks/chunk_003.pkl` | 116987944 | `2a13d2a3fead6b36fc6beb1bc4e47d6a35edc98eee7c5aaf73236fcd8d2d8def` |
| `chembl36/e4/v3/packed/chunk_000_W1.cspk` | 449553808 | `bcd9e07f657dd852340f12bea6954827779eeeef8a9176254561c1128102e091` |
| `chembl36/e4/v3/packed/chunk_000_W2.cspk` | 45573504 | `bfee6843d7a040ebccc1d6d8a65895ed4b96902fef06307f035be11a06714872` |
| `chembl36/e4/v3/packed/chunk_000_W4.cspk` | 44838416 | `a281e6620f0bc7a6ddf04f9d5d8fa7a5ca8be16f47381a26ad59c1ff3b431bfa` |
| `chembl36/e4/v3/packed/chunk_001_W1.cspk` | 435477328 | `357ebbae25d089c9c2632c3db602313c6efcb926a4fe6ba54f357ae229c01128` |
| `chembl36/e4/v3/packed/chunk_001_W2.cspk` | 57904400 | `3e590280c6d60018491310f0c23bdef5221bc8f03e82ea00a5a7726eac04d653` |
| `chembl36/e4/v3/packed/chunk_001_W4.cspk` | 48617456 | `e8c92d77b6597d0d080d6d39e67fa05e1a9c5de3e6d7c6b4321ba4a2d2352150` |
| `chembl36/e4/v3/packed/chunk_002_W1.cspk` | 481756512 | `8dbc75f7794f875e39b0c553bd1027f269405f2ce98ee7a2999bd99d8499c459` |
| `chembl36/e4/v3/packed/chunk_002_W2.cspk` | 21980496 | `e5c3116de3700e5e2127887b73b4a057d55f05e2c0b88ed8d97f86f10fc3d21b` |
| `chembl36/e4/v3/packed/chunk_002_W4.cspk` | 18394240 | `c83d6efd29fa1f3289444f266840e2d5cbc04f95bbe7ec843f699cf7b44b02b5` |
| `chembl36/e4/v3/packed/chunk_003_W1.cspk` | 461304416 | `010b2824576cd249cf609d50c54ca7008d3ad1bc48f7b3c177c028c00645fe20` |
| `chembl36/e4/v3/packed/chunk_003_W2.cspk` | 48256704 | `2b02317517358af1e01c30cb0629f7a712542e247f5d9979aee7373a6d52e3d3` |
| `chembl36/e4/v3/packed/chunk_003_W4.cspk` | 50439008 | `05a28094138ea9201c6f47323ef75078dc9bc4b45e56b090f4a2f8ef9cc3d4a6` |

## `chembl36/x4*`

metamorphic sample: `experiments/exp-002/x4_metamorphic.py`, `experiments/exp-003/x4_gpu.py`

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/x4/variants.pkl` | 17352575 | `5360775c857d2d29dec5119cd438b0e846842cfd6865a7ccab86a71f89f3a811` |

## `chembl36/gt*`

RDKit ground-truth hit lists: `experiments/exp-001/rdkit_baselines.py` (R3, see experiments/exp-001)

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/gt/R3_full.npz` | 24005670 | `0bab089c4fbe9a6b10fb5498ebc58ad8dc777f5ee13a9e7da6f38f504a6e4e92` |

## `chembl36/nsys*`

profiler traces: `experiments/exp-001/e5_profile.sh` (diagnostic only)

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/nsys/E5_lib_dfs_b2048.nsys-rep` | 50391703 | `3d08bbaafa84d8cad50df52c718a3453544e53d339c06ae8774872950ec69cfb` |
| `chembl36/nsys/E5_lib_dfs_b2048.sqlite` | 194740224 | `866cfb48151e12947dd414e67dd33e4f71b99113b3ca9c3b07baa8f5524a0349` |
| `chembl36/nsys/E5_raw_dfs_b4096.nsys-rep` | 294821264 | `2a68e73fdf70d8f814d6754ee50f3315b5fcea4c589c6e98e6a64d0e75f47999` |

## `chembl36/nv_hits*`

nvMolKit hit sets: `experiments/exp-001/nv_bench.py` (needs nvMolKit 0.7.0)

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/nv_hits/E3full_lib_dfs_b2048.npz` | 28473770 | `77d9c78419b39191cdd8afc26e62b12b9c7b8df7657253015ffe6c940fd12c06` |
| `chembl36/nv_hits/E3full_lib_gsi_b1024.npz` | 28473772 | `eb8927ded301a8d8daf78040cbb88cac86f349afab025e0b99f34257a1bc8b29` |
| `chembl36/nv_hits/E3full_raw_dfs_b4096.npz` | 13546033 | `6c07c5bd2227f8f5d89f9f2d1162459ef6014a9f573e24d4d151cfe334af31e6` |
| `chembl36/nv_hits/E3full_raw_gsi_b4096.npz` | 13546033 | `6c07c5bd2227f8f5d89f9f2d1162459ef6014a9f573e24d4d151cfe334af31e6` |

## `chembl36*`

ChEMBL 36 download and derived stores: `data/scripts/prepare_chembl.py`, `data/scripts/build_blobstore.py`

| file | bytes | sha256 |
|---|---:|---|
| `chembl36/blobs.bin` | 1284182539 | `bd2cc580f416c3cc89f094a7972a54503bc1d00a50fb7748e61d170414399e0b` |
| `chembl36/blobs.off.npy` | 22838536 | `1a86302a92bb7e3f88dab5d0d2a5998f63d1c6dfcf9554844dfa9100c840f26e` |
| `chembl36/chembl_36_chemreps.txt.gz` | 286873029 | `f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4` |

## `edge*`

edge-case molecule set (edge100k, from ChEBI and ChEMBL): `experiments/exp-004/edge_set.py`; counts in `data/edge/edge_stats.json` on the research machine

| file | bytes | sha256 |
|---|---:|---|
| `edge/chebi_3_stars.sdf.gz` | 59910704 | `6ac8bd35291f01588b89846ff94d02b88e73ed864c83f1e33bdeada6948c2dce` |
| `edge/edge100k.pkl` | 89227257 | `0cb5729c918f8b6ad8fc5a7887180d72aeec9757fa577f164177bf474c4d6d58` |

## `er*`

Ehrlich-Rarey benchmark and derived files: `data/scripts/download_er.py` (pinned URL + SHA-256), drivers `experiments/exp-005/`

| file | bytes | sha256 |
|---|---:|---|
| `er/blobs.bin` | 40530625 | `f55367fc923b1a0ca91fcc92543aa48f41e3049e13bf133fb906715702043c6c` |
| `er/chunks/chunk_000.pkl` | 41638648 | `e233544a2a0fb469e1d31f881eab2190a2fe58bb717c2400ffc3f55bd601de2e` |
| `er/data.smarts` | 5736852 | `04371f727968fa6785965ecd829e5e2e819c23e20b7e9f92e8db380c65622c32` |
| `er/gt/R3_er.npz` | 105563672 | `22db575f38bba0973b96ab7c7ad2f8090c3483c4c93ed0f20734653c83a959bf` |
| `er/nv_hits/er_lib_dfs.npz` | 9525294 | `8e25422e6f5e7830938cea5647aaf8f5ed0641f359c95f506f7a0034d44bce27` |
| `er/nv_hits/er_raw_dfs.npz` | 3493563 | `5ce4154cadd62cc108df8ffce3ebd0391fa7cf3c4f2109fa39ca593590fc95db` |
| `er/packed256/chunk_000_W1.cspk` | 176655168 | `f9c164b3a10481f3797cec0c0c4793d4de984abf6a7ea0645e221c135e04929a` |

## `exp007*`

ground-truth matrices of the large-catalog study: `experiments/exp-007/gt_pool.py`, `merge_gt_full.py`

| file | bytes | sha256 |
|---|---:|---|
| `exp007/gt/gt_100k.npz` | 393074772 | `e84f79d76d6696b091743817ec9c33778c7e089e14ae05a3c709e4e737b554e5` |
| `exp007/gt/gt_100k_int32.npz` | 196537758 | `1a17bd2fc299283020137a7da96d68bc7778481dbc930ebb21fdf02679da6900` |
| `exp007/gt/gt_full.npz` | 5505572748 | `619e7b8270c95c719d9a0132ad98fde77de9e4a323e30f487d1d345bc2da0183` |
| `exp007/gt/gt_full_K1155.npz` | 219619776 | `3d06fe127cf844239a63be75958106ae94d736308c74f0cd362eae51dd92f19c` |
| `exp007/gt/gt_full_K3000.npz` | 3662970108 | `95e792952d8150aa90185b800059fbb5a22dcf05579735b450ca8cd876237536` |
| `exp007/gt/gt_full_K7605.npz` | 11230763692 | `4036c01a833c016f2690aa69e54c2cdfc39704007fe6db01eeae04bda81e1a13` |

## `exp010/corpus*`

application-study SMILES inputs: `experiments/exp-010/make_corpus.py` (checksums `experiments/exp-010/corpus.sha256.json`); includes ZINC molecules, not redistributed

| file | bytes | sha256 |
|---|---:|---|
| `exp010/corpus/chembl_000.smi` | 17233539 | `adda4450cd687e97c6a3dbe1af6e2abe29df0d96d14186e30b5fc4cde18f209a` |
| `exp010/corpus/chembl_001.smi` | 18704508 | `40a68ea06f0aa85da559413187da932a2d50f2d7b8937fd29801f3aab0627ba9` |
| `exp010/corpus/chembl_002.smi` | 18794257 | `94d0c3b6537aa3e7ce12041d3851b585cdcb691e5d511c613cc50f5f7dea909f` |
| `exp010/corpus/chembl_003.smi` | 20092454 | `0c0464d2c72aebec7c2948235f7c51a496d20a9da12c7373daa1b701480c6b82` |
| `exp010/corpus/chembl_004.smi` | 15894324 | `11ffaaa5f8f6c87d5fa9d7a64da59e804fc017a2eb2a73b78701daee1b3d34f4` |
| `exp010/corpus/chembl_005.smi` | 18209167 | `5858c040be4a07b2e7e61363e5fceec460e19a16db58baeacbb338f8341756b4` |
| `exp010/corpus/chembl_006.smi` | 18794267 | `ed9dfa1a916a29d56051c6873a8540cbb1c1c50d6c7b49b9626f931f4b5d729a` |
| `exp010/corpus/chembl_007.smi` | 17689881 | `334938599991043894abd1d68d1a7cf7d610627219c7b812bdc273264b9f5683` |
| `exp010/corpus/chembl_008.smi` | 19135155 | `d73c2bf5fa0adb935bae318bae0c46b54b304a44c4f0f7955c27e77cfe63aa02` |
| `exp010/corpus/chembl_009.smi` | 17108785 | `0a95652d16347e4db1110327d6ec25e883d43d5e71ad0aab15d660ee6ad4b197` |
| `exp010/corpus/chembl_010.smi` | 19456248 | `79f604f112739f52ba5554840b78ad4b26e8b4ea766b6e07970c1c0d476dd07a` |
| `exp010/corpus/chembl_011.smi` | 8503747 | `ed859b9a6187894199ad8c036be96039a35bed09e51c6c4837cfa5b44cca4c30` |
| `exp010/corpus/edge.smi` | 12342966 | `013be7ed30ec86bf186785b05e9148231a241fc3f208f219914893fa17daa957` |
| `exp010/corpus/perm0_1m.smi` | 73421709 | `a44b497bd593557d08fd7945c1f236d807c49c8ee1ae91f359bb7573d83444d5` |
| `exp010/corpus/perm1_100k.smi` | 7353713 | `5ee7351430b5dec32d6c17a79a9b30f06e4e1ab94a7460fa156e8f5fb35e408c` |
| `exp010/corpus/zinc_000.smi` | 13090056 | `192c341c5fefd8782c3582d56271f25f357ad9a2fe880c44122123e0db5cb332` |
| `exp010/corpus/zinc_001.smi` | 13185885 | `2beee5cf2a8c0b906be2cf985ac51e13b248a3274fc79c02572a733004a1f400` |
| `exp010/corpus/zinc_002.smi` | 12822548 | `2a51f3650a166adf6724d5eb7c4d808ffb1c88af992fd0fe8db32b54003d37ea` |
| `exp010/corpus/zinc_003.smi` | 13137077 | `6ae429ed5706d5ec76d0f4c089fc7cd09ea019a99dcbd4acffa45d6d41ae6760` |
| `exp010/corpus/zinc_004.smi` | 12929597 | `a0e24cf87e3067ecfb75efb8735bc423dec087a4fc247529d355f218fcecf746` |
| `exp010/corpus/zinc_005.smi` | 12884896 | `d60212577f9ea815b5bd952f5e3230c1b460c547cee01fbebfc18c10a59bf505` |
| `exp010/corpus/zinc_006.smi` | 12747246 | `a469f13d409d084c9f199a4084d58adea827f127a616f87d8c98db1743f029f1` |
| `exp010/corpus/zinc_007.smi` | 12940402 | `ec198230fcd1e3e19c070303da5a0f29d69ff66c8746e53d1b1be6a8302953e9` |
| `exp010/corpus/zinc_008.smi` | 12692928 | `8b1b61f6a1dc71fe2eabe9c5f7c3552eb1826b3e0e92d1ed945414591db16645` |
| `exp010/corpus/zinc_009.smi` | 12730507 | `735739aa2c5fda88f7948954d465a9dfdea4dad11d7c96229e92681c9f1590ed` |
| `exp010/corpus/zinc_010.smi` | 12905825 | `e1dce8fe104ea7a3a00f9d5ee9b196afd1c3553efbeb3a60e7d5906057c023b4` |
| `exp010/corpus/zinc_011.smi` | 13990051 | `4d83551c264db89fba9e508ecc4bfe81203f1992fb95f379c6bb58131e99a86e` |
| `exp010/corpus/zinc_012.smi` | 13822594 | `2ac47dbe39062d3aee64039927284b69ed27c102bce213e2469500bdd1ffc28b` |
| `exp010/corpus/zinc_013.smi` | 13717265 | `964eaaf7ba14d9a124a8359c483e0795ae93b163650632028717bbbaf248649d` |
| `exp010/corpus/zinc_014.smi` | 13571091 | `4131f0436521da5ab433cf1481f205600cdf1c68ef36ceabbd96ef4a36255ecf` |
| `exp010/corpus/zinc_015.smi` | 13383817 | `8418f8729630294de9e76fff575fa5ef58264420f595a3c28ceef5b9a43fe2ea` |
| `exp010/corpus/zinc_016.smi` | 13973176 | `a85e375e27676f53655a50462af50e788ca165691d7ecb3565ef36e7f2e22619` |
| `exp010/corpus/zinc_017.smi` | 15011890 | `14487aa63a82893d3e5928298446363adad3a3be62a6235175aa00fe2ad200bb` |
| `exp010/corpus/zinc_018.smi` | 14892387 | `20e1992793df931beb778e8cdbec1150cefca52dbc5a804aee38de8001ab434a` |
| `exp010/corpus/zinc_019.smi` | 14843264 | `2b2cfc41851ec3272edc3df186d67e6bc8ee1c1e57b9b66ac84cdc59eda7c41c` |
| `exp010/corpus/zinc_020.smi` | 14835152 | `53a17ccb244538ce0cd48addd848c286504cd068bf4218c654560977b2615acf` |
| `exp010/corpus/zinc_021.smi` | 14736112 | `69b695f94d5382e62241cac1b898c51cf60e1de2e02d93f62a8da3f5fae14667` |
| `exp010/corpus/zinc_022.smi` | 14748752 | `2e32c8d515840143b010dbf0db4146841050c2eff6a40fbe7a19b39c78375052` |
| `exp010/corpus/zinc_023.smi` | 14540156 | `d883f10be50c51ccd90ed68773b615c0b47ca30ed350019393a7d0e547b0f336` |
| `exp010/corpus/zinc_024.smi` | 14537547 | `871143f87cbcba3785e1073ecedced4a9fb85684b0ec926ad7acd9fba6c6a475` |
| `exp010/corpus/zinc_025.smi` | 14508101 | `d32ebd0f19960c5f61875842890b055e9f22fbd3572b8f98761e258455b417cc` |
| `exp010/corpus/zinc_026.smi` | 13977886 | `1a1be7e2ef226ad90071097a2e8c3f96e5c2288630723aa9d0e5532dd1217759` |
| `exp010/corpus/zinc_027.smi` | 15917100 | `a0e7f9e250a275c84d0e04bc8b60e6ca7488a5c9dfec3975685d85ca5884480e` |
| `exp010/corpus/zinc_028.smi` | 15805476 | `763a547f5e79c160a422b96d1e751e2b4ce3261e32f90a768ab787ee40ece78d` |
| `exp010/corpus/zinc_029.smi` | 15531228 | `ee1e99239cce50906d2fdffa82f83e0b526a8bb7d813729874f3b27a251f5afd` |
| `exp010/corpus/zinc_030.smi` | 15358201 | `ed60d7959e7eb7c777eec11ec694440f08bd4dcd65c80970724b33e84b7b35ee` |
| `exp010/corpus/zinc_031.smi` | 15094306 | `c04c72a93ca7c6ed749710ad9b82c58c6bf8dc51f9f7347ffc165266a0eb5c87` |
| `exp010/corpus/zinc_032.smi` | 15103903 | `7d802392347ce08f90acdc13a03f1ef2799854129cf207012a7e099d0337bb84` |
| `exp010/corpus/zinc_033.smi` | 16356161 | `c106501dcb16154c811db54de72bd9270f5369ebb88283553b4ac98f5999eb1e` |
| `exp010/corpus/zinc_034.smi` | 15903585 | `8f86d931ebf92c14428751388c17da51859dcbbb96fdd0145fa4dc15dcd066ed` |
| `exp010/corpus/zinc_035.smi` | 15819043 | `c4ab748edbfc5a5ba2d865bf618c5d62839c62e60b92bd343f32ff6256d30a56` |
| `exp010/corpus/zinc_036.smi` | 15615774 | `0ffe1a6a3ba09139bd8e12fe925824faaf82dc9a7f1cb25f2db932564b61668b` |
| `exp010/corpus/zinc_037.smi` | 16691273 | `7dffdf3c5c562c0ed1f70894806599a6f6f81d7c56ce0976ce08cf1bf91168f9` |
| `exp010/corpus/zinc_038.smi` | 16327644 | `c2a2d6dcb6faebe88813c527f266176861ff41a1c3b1a8be95e11d88b69ed2a2` |
| `exp010/corpus/zinc_039.smi` | 16068356 | `73301010d0fb54a5c762575f962242e393bf8e2c7df1c49ed220d2aae8c7f894` |

## `exp010/talus*`

third-party LGPL code, downloaded by `experiments/exp-010/fetch_talus.py`; not redistributed

| file | bytes | sha256 |
|---|---:|---|
| `exp010/talus/kr_filtered_atomtypes.py` | 4907636 | `39bb2ba4aaabc5819e2eb8e2f5ac52e2e972cd5b3c8bae5bc9cc1d3b5c5df49a` |

## `nvmolkit_src_dl*`

third-party source download (nvMolKit, from its public repository); not redistributed

| file | bytes | sha256 |
|---|---:|---|
| `nvmolkit_src_dl/nvMolKit/.git/objects/pack/pack-aa414ed6fef681a3f5dcd769e39d92df26b19ad4.pack` | 10833635 | `864aed92f11eb06c6131fc576aaa480e3f550517893527867f66dbb9b3055afb` |

## `zinc*`

ZINC20 sample: recipe `data/scripts/zinc_{sample,crawl,parse,assemble}.py`; ZINC data and ID lists are not redistributed

| file | bytes | sha256 |
|---|---:|---|
| `zinc/blobs.bin` | 3335034681 | `bb2180bb6ce72bce8b540db5512555e7a7bae3b5144a727dbede72192089c0ea` |
| `zinc/blobs.off.npy` | 80000136 | `40c642fab089d6c11957a38a4bc608bec942aa44110d739d414dad28f4468cec` |
| `zinc/chunks/chunk_000.pkl` | 74425424 | `7bb55cb21ee6261d77554cdb4120e2f7568f22c48e4001ee1a24239b8e34895e` |
| `zinc/chunks/chunk_001.pkl` | 74064726 | `08db7692eb4a73b63739c092970f802d8a6b261812ba2fdae8b6e5727c55b9c4` |
| `zinc/chunks/chunk_002.pkl` | 75663451 | `b1d5a4a8a80efc3feac166e3ac6cf46e63646de470806b836cd09aa2225d0ded` |
| `zinc/chunks/chunk_003.pkl` | 74445257 | `c7ea6bf25ede2b741d70e494a774bffcd9ef36c28a06853f450a7ec0a3879217` |
| `zinc/chunks/chunk_004.pkl` | 74751775 | `4f6a48018ce4609a6d5e2bf9b7f9f951a0dc60a533bd1cce8561ee1ebdb4cd9f` |
| `zinc/chunks/chunk_005.pkl` | 75405453 | `a389d6423fd882a28de47399f9b6d427df1b7f9f5a4f9df6102e06abbeee2aff` |
| `zinc/chunks/chunk_006.pkl` | 75515803 | `5484bbd0dd53245514ce59cf26a4a375e284a653d55e45b57160ba7663115333` |
| `zinc/chunks/chunk_007.pkl` | 74952330 | `00cff748d7d7e370d4ebe1fe64a642c7a8262ac53555925d76bf2802f21638ce` |
| `zinc/chunks/chunk_008.pkl` | 75504228 | `b6b2d67019dab6438651da50ec16e5384dcd0fdac3bdd1e17878ba57eb321387` |
| `zinc/chunks/chunk_009.pkl` | 75373647 | `bb7f3b76c972af008beff4d4d19666aa9a6aa5230fdebd6cceea40adbc25d24f` |
| `zinc/chunks/chunk_010.pkl` | 76522685 | `586cf0b4f5f35b67aec41fda1097248c4a80cf6adaf85328a08ca487fcfefbde` |
| `zinc/chunks/chunk_011.pkl` | 83303075 | `36062df010779f1aa038fb16d7dc0c6ee3ec3ff130c2a69593ed169f6a871247` |
| `zinc/chunks/chunk_012.pkl` | 83796771 | `39aef0fe791527b42801e160223e0fa79095c1b9994492dbd73f992b64d6e776` |
| `zinc/chunks/chunk_013.pkl` | 83563600 | `e5ee357a0188561767dfbf664b96f229a097d502687aaae3736893b4a522504a` |
| `zinc/chunks/chunk_014.pkl` | 83299766 | `3adc080b5979c89a11695174f40e941e4ea99f1b12f2a685b7ddd657bec550b7` |
| `zinc/chunks/chunk_015.pkl` | 83198185 | `0284aa1b6e48df1419bb85e705536d22c0bcd2eacf994313404aca95463dc79c` |
| `zinc/chunks/chunk_016.pkl` | 85321566 | `75fb06b9c62de7a6fde66f9af9230fb9e0ce628c14de0c4c977dbc6188e042be` |
| `zinc/chunks/chunk_017.pkl` | 90868091 | `6678cce2e3d0aa8daaa76f3b57895d6805ac4e4fc91c07553d139bd089cdb1ac` |
| `zinc/chunks/chunk_018.pkl` | 90468994 | `3217d237b7130f9d45da58f53dac05743e106d137736cfebacc4c2def2b10c52` |
| `zinc/chunks/chunk_019.pkl` | 91445889 | `1f692ea4b636af01bdd38e739d349dcebc6a3fcc41fc3d6b7aff0e58cf2d43a2` |
| `zinc/chunks/chunk_020.pkl` | 89324782 | `9bc6a4d3a263c3055e06a7875295bf560bd4eb62fa246b9bd74d980e50251f53` |
| `zinc/chunks/chunk_021.pkl` | 91054763 | `85803039e9d7afa53dcdd9bbf1209ab9e4908a94a266d0bf740e3ca74a7e3dfe` |
| `zinc/chunks/chunk_022.pkl` | 89872488 | `7a44cf184d4b3cd298900e43273ddddc368d7a04effe59df66f5d749d6bbeb8b` |
| `zinc/chunks/chunk_023.pkl` | 90797287 | `f958e686e84ed28196459984c6c3ca9e3fe9ada9a22212a4ee0e16504cd048e3` |
| `zinc/chunks/chunk_024.pkl` | 89700189 | `3a6c04af1b789def9d2387e9084d4df29ce2af89c19f2a628a4f62ca58247ba7` |
| `zinc/chunks/chunk_025.pkl` | 89669983 | `707689a67d8528efcc180318e32c76cc4cc6d0b62c7644a7935b8d705ec29b09` |
| `zinc/chunks/chunk_026.pkl` | 88585053 | `7f8526a96894a82d0951ea449f0520e9c0e80080819a831b0fd92a7d0e5dd888` |
| `zinc/chunks/chunk_027.pkl` | 94893503 | `e87c0073934cc41ec6866abfa8da40fd3aea3f63f12b299b465cbfaf3219a742` |
| `zinc/chunks/chunk_028.pkl` | 95127466 | `68d1b089babbf1c8068e431d880ba26f97a7b838c67c57e42412a6ed2f4cb6cb` |
| `zinc/chunks/chunk_029.pkl` | 95565035 | `cd1d46ebcb98097ae0b1f9479c6d54d0bdca5ffd2981e9e26cfcb9035e32f6d5` |
| `zinc/chunks/chunk_030.pkl` | 95545926 | `5bfd5b2fe51479d627bb365313c8ec5a32cbdffcf6bb266e9563237d139533c7` |
| `zinc/chunks/chunk_031.pkl` | 95411066 | `7dfa97d61250479109c073c6d409cdedb150bb6bfe676da4be1f7b1d8a52d76b` |
| `zinc/chunks/chunk_032.pkl` | 94857973 | `1fb1c3f6eee29a02b40c3bb8f2aa16df96baa922e50b1e0766d1e670b1876caf` |
| `zinc/chunks/chunk_033.pkl` | 100015030 | `45b4c88a1562021e85b7e63f311d098905ee2c34f81d4a7c2c2e912d62fb8a1c` |
| `zinc/chunks/chunk_034.pkl` | 100616561 | `8558967b8b31aef1f33697e1dc078e793b40531e1a97530a27262f1c36940d3f` |
| `zinc/chunks/chunk_035.pkl` | 100347971 | `aed1cfdb5018e909f22ec419d91906753fa7628413ec616667fcaae495523427` |
| `zinc/chunks/chunk_036.pkl` | 100391842 | `65c9243b676049fec4de9053800b385b90595f75702d0808e0fbab7a6bcff76e` |
| `zinc/chunks/chunk_037.pkl` | 105008905 | `6d8393b3801262cacf55ad03797e8609cf94c9d2a86d144d6329863012dc5a37` |
| `zinc/chunks/chunk_038.pkl` | 105907901 | `9a9ecdb3f7ce9f08a07323bf52122bf23ebe69b7aa71980947642d7978c46029` |
| `zinc/chunks/chunk_039.pkl` | 105772079 | `2fa2994401f0655c2f6337787a4579493849fd2dacab6ba138f27b90f1266852` |
| `zinc/gt/R3_union.npz` | 310479654 | `25adb066acfee30c2aec3ba3e3e98f2a974d8f37a637d38c5192b200ac775912` |
| `zinc/nv_hits/zinc_lib_dfs_1127.npz` | 76526281 | `14372709268abec4fc8d6fb9742947b2e22cb994c821a10d7e64bc0582134141` |
| `zinc/packed256/chunk_000_W1.cspk` | 308320144 | `7bd6225e53b1ad7534b78f985c660c05d4e941a870716c4cf4d563645f5f4526` |
| `zinc/packed256/chunk_001_W1.cspk` | 305313680 | `ef96057ac0042daf01423a1656f0c395bf28e2438aeb71aff4158c0a2806efcb` |
| `zinc/packed256/chunk_002_W1.cspk` | 311840208 | `e32240490d41ad7849ad13d9bca536680b49a7365216540bd0f47feb6c77193a` |
| `zinc/packed256/chunk_003_W1.cspk` | 305549072 | `23cb36d7c9159ab3585101838e9a6614b0e265f4644657ce426e40e7847188c4` |
| `zinc/packed256/chunk_004_W1.cspk` | 307576336 | `eec760f551050a144120557befbf2c2d14535d3fa71b57c04c139bf9a71ed7eb` |
| `zinc/packed256/chunk_005_W1.cspk` | 309262480 | `01c69a153b9b00d131180f8436507529e8b87edc2aaf4314d2f306829ec19e44` |
| `zinc/packed256/chunk_006_W1.cspk` | 309790736 | `ce1e6be736019dd633b6ef11c7a82b9b65dcd42a4f7416516f5ffb14278c8f43` |
| `zinc/packed256/chunk_007_W1.cspk` | 306845648 | `9865943ccb3f9c1ea00ef46dc8009e5950c7a8ab4d74b373e9dce67a4e3678f6` |
| `zinc/packed256/chunk_008_W1.cspk` | 309017040 | `987e91646191051a562bdf837d6e51bdbdc64273ce66e2bf9fd0d8f81fd186b7` |
| `zinc/packed256/chunk_009_W1.cspk` | 308269648 | `50cc0cf71d758079219edce4d26b92efa54ca98bbf38a3086ccadd14c2d091da` |
| `zinc/packed256/chunk_010_W1.cspk` | 314960208 | `87ce6393af854d47985416837e78c1d008a4cdd43e2cd8c070c5d853d748c371` |
| `zinc/packed256/chunk_011_W1.cspk` | 352268880 | `2f8eb4cb776dadea30831194e0b5c0e1a26407416cf5ed70f78baf1ce41b3dad` |
| `zinc/packed256/chunk_012_W1.cspk` | 352557328 | `707fe00fc39eef01d27479e7d115650784240569df8d45cd505ec427376a5cd3` |
| `zinc/packed256/chunk_013_W1.cspk` | 351322384 | `5f23bf0929616b574a2106d70970cf96518a710a57d7e5102b8435e9965fafaf` |
| `zinc/packed256/chunk_014_W1.cspk` | 348725328 | `e808067b7c892a4726a91257f35fdce220000489955ad41337b53cb2cc2d0913` |
| `zinc/packed256/chunk_015_W1.cspk` | 346605136 | `1ff2d26dbb635116b8c70f70dd8da523312baa0451b3e8d61d509b7b7e5fe701` |
| `zinc/packed256/chunk_016_W1.cspk` | 357710544 | `ae23f28c17fe329974fdec42c41edcc9629fb00086c3d4eb537934d7c302e343` |
| `zinc/packed256/chunk_017_W1.cspk` | 386929040 | `961272ab6078d9739200a1aa9c7ad92093c51d4104daff349855d04f3e110b70` |
| `zinc/packed256/chunk_018_W1.cspk` | 385892368 | `c91131a902ee04a42116096098ac126fe14fcfc8b04a9ee21d451e1ca4f7b4c9` |
| `zinc/packed256/chunk_019_W1.cspk` | 387553808 | `fd6447c451f9c5c25939be6df60de3e08bec23eeef60552ba93ed57cda715c7e` |
| `zinc/packed256/chunk_020_W1.cspk` | 381813008 | `f7258996390259e98944b1ebcedf00dca9560776293ec5eab5d054b5c538089d` |
| `zinc/packed256/chunk_021_W1.cspk` | 386745104 | `cd816e6798dd8f79a970818fb71fa46a2e99a36cc302de9031e2a19e8ac31372` |
| `zinc/packed256/chunk_022_W1.cspk` | 382807632 | `194f48c7942c107ab2045c45c3d7662cc2b4c1e19393ab7a22666c90c4eb2eef` |
| `zinc/packed256/chunk_023_W1.cspk` | 383885200 | `ca1be2da7467ca82bd70741dd37b3b11c74e971902a79ecd7322d9ab15eedcdc` |
| `zinc/packed256/chunk_024_W1.cspk` | 380284048 | `c031c5fb8313bdf62e2ecc950475d7aae39e4908db277ebe278bb87ef6271198` |
| `zinc/packed256/chunk_025_W1.cspk` | 379625360 | `876e9e795f63ae8f30548e9b920da8bd0896a249dcd03942b7cc403e57105b5a` |
| `zinc/packed256/chunk_026_W1.cspk` | 369988240 | `02638311dc56c5a70be0be1818ef26a2979fefc0086f92ba8aafd0eede91e469` |
| `zinc/packed256/chunk_027_W1.cspk` | 405799888 | `1b37d64712443ea3639f61526c7829de312ccb2714cbfd7d91f536a509f6fbde` |
| `zinc/packed256/chunk_028_W1.cspk` | 407509904 | `35edb62fd5cd3e8e88c90748568945eabe36832721ddbd7abe993397f074996c` |
| `zinc/packed256/chunk_029_W1.cspk` | 407596624 | `ab509385337252bde2d22922c24b5c3c00509cc68ffb5b7b171b402baf4cf737` |
| `zinc/packed256/chunk_030_W1.cspk` | 406857616 | `5120b4899cd4a15c260c401ca533624d7513aa89f0f1003a3cb5565b13ed269f` |
| `zinc/packed256/chunk_031_W1.cspk` | 405109136 | `ad03a4779e57340cc9474b5f4c1079c1342f5e58bd7287e0b88be9abbf853a96` |
| `zinc/packed256/chunk_032_W1.cspk` | 402814032 | `7af1f5a105740bec5e34e960cccdf5039d5ff2dd761e6156321af2a2f7975109` |
| `zinc/packed256/chunk_033_W1.cspk` | 432051408 | `c12802bad5efa09baf3f190ed66247bb5d857b8dabf069dae70daa582b56fd57` |
| `zinc/packed256/chunk_034_W1.cspk` | 432230352 | `c513ffebb0f260f76a7951e5e3664166fdc92542edb82a1f417082911850e1bb` |
| `zinc/packed256/chunk_035_W1.cspk` | 430657552 | `a930716e337c81b3c0fff30c84157048d9881a18aebcaec83afa62b0104a1a7b` |
| `zinc/packed256/chunk_036_W1.cspk` | 429350096 | `335018eee88b76a666358361a78ff0e20a554ba05449b07861dab37df627cb0b` |
| `zinc/packed256/chunk_037_W1.cspk` | 455823568 | `87dd5444bd1c91ba27eb61a4307c820f9836aa4ab9ac6db0a0c80aca5a651293` |
| `zinc/packed256/chunk_038_W1.cspk` | 456937232 | `8fb54f606e0506cbaa1707ec03613cec23478f03ef2b3ae2b0064fa05e1d3a0d` |
| `zinc/packed256/chunk_039_W1.cspk` | 453943120 | `91a67726955b3bacf9f0f9a3a6d9c09955ed3690ca7b86a0417326de06a87adf` |
| `zinc/sample_parts/CB_CBAE.smi` | 4631415 | `727377f8c7d13315fd7075a78155ac9c1aa35fba6ac24f845090cd22162f0841` |
| `zinc/sample_parts/CC_CCAD.smi` | 3693561 | `c52c425742a5321dff47790815bdbe71de8e24c583d2ab2e571e5b2045ca47e6` |
| `zinc/sample_parts/CC_CCAE.smi` | 14512390 | `65c1bc024bb2e3d219d27996394d04c645179453a915d21c19e325a36b160d9f` |
| `zinc/sample_parts/CD_CDAD.smi` | 6800391 | `764fdd18ae24cb635506f578a1015541c2b2d35f12524ab6bc90fbcfff515588` |
| `zinc/sample_parts/CD_CDAE.smi` | 28037833 | `c117814abd8d6acd95b940c5b92b5ec10ddea4829f6c721cca84a1c49c7344b3` |
| `zinc/sample_parts/CE_CEAD.smi` | 3732338 | `9a0f6e9617be7d30426cdf2f6fe4fab10f32227deccdcf0490c985db8be6f764` |
| `zinc/sample_parts/CE_CEAE.smi` | 17048375 | `e31d7c0091d58ad618c312230bf989ece0da3023e79ca15066b127ae772d3a39` |
| `zinc/sample_parts/CF_CFAD.smi` | 3193413 | `74e319d1fdc59eee5d9465bc6f074e184a110b79884a69586031e82ca8a4fd26` |
| `zinc/sample_parts/CF_CFAE.smi` | 15315322 | `663cec2fa03a37e26447bd95c395e24c1e7ca41a6c5d5e515820413cedcfdbc5` |
| `zinc/sample_parts/CG_CGAE.smi` | 12111231 | `46f37fbe821fb86e62de38f1883154d510659e4645681b2f141428537fdd1eac` |
| `zinc/sample_parts/CH_CHAE.smi` | 8033772 | `33457e378587fc6e5bf7857fd037647f8d72184deef7720fb1a44ac8edf0394d` |
| `zinc/sample_parts/CI_CIAE.smi` | 3779733 | `71a0657e11a05ec82bc23fa9d43a023cc42be64c0b6cc13f86bf7c15b9606db4` |
| `zinc/sample_parts/DC_DCAD.smi` | 5651333 | `265d2d2230664142087e09984e8815760e249d011fcedc36d0853edf4f83de68` |
| `zinc/sample_parts/DC_DCAE.smi` | 4330356 | `de2f218d77e82417675f0286d46d71a02c0daa185dd6c9b1e1f3e6e742454e59` |
| `zinc/sample_parts/DD_DDAD.smi` | 10463903 | `5476abdff31fb81d8173a0e7f48c303157bd0f75b8dab8624029eb447327bb6f` |
| `zinc/sample_parts/DD_DDAE.smi` | 7960917 | `5c0de73e1f412eb82bd6b0176fb745e0701cebe607f1cac15654f649152d3162` |
| `zinc/sample_parts/DE_DEAD.smi` | 5929366 | `ee6ecb8431d7225736a5b7c583dec51e7abc4f24360061ef4a2df36bdd446d50` |
| `zinc/sample_parts/DE_DEAE.smi` | 4840920 | `a904c2c4116e013493fa5eb4353c8cae5af41150811ebbd443faea9891f53c02` |
| `zinc/sample_parts/DF_DFAD.smi` | 5264718 | `1e559a3c285b46bb9185e51f322e7420a4345fb744b103d532fc3ddb7f4f1534` |
| `zinc/sample_parts/DF_DFAE.smi` | 4806820 | `16ea62d9d4965a819391c476d2c819c9957dd7a1ba6b914526f4845f56259302` |
| `zinc/sample_parts/DG_DGAD.smi` | 4013237 | `736da73389615de7ba699d964b6fdb8c0f1c61d143db4b291e2192fcf5026080` |
| `zinc/sample_parts/DG_DGAE.smi` | 4107222 | `8bf63050b6cba2c22fecaf54adf0a02235a302e0818aa75801dab3c08b6cf86c` |
| `zinc/sample_parts/EB_EBAD.smi` | 4218108 | `f189376d7215f69311453a7bee465bbe37c3993eb0532366b42b0fa1272d2dc6` |
| `zinc/sample_parts/EC_ECAD.smi` | 12932726 | `3f6264bab519bdc80a72530aef3ec7e1f2da85a6da58ec63395badf911dde935` |
| `zinc/sample_parts/EC_ECAE.smi` | 6973579 | `99d0b42ce6210330e7cdc38638533e76a6964497910aa4c47eaa728dd9985f2e` |
| `zinc/sample_parts/ED_EDAD.smi` | 24375428 | `b086d5c25d2cce0e7668862e3e340d3d3cb8fb1c586152db117506f857448335` |
| `zinc/sample_parts/ED_EDAE.smi` | 13643197 | `99e9e46a97afd2acad7c4bf3bb908386cc9eed59cd29793847210fb72b07044c` |
| `zinc/sample_parts/EE_EEAD.smi` | 14124066 | `9fe5e5b2e4a6ff2e9889aa774eb81d4ae29688d42dba3c6be0470a5565107707` |
| `zinc/sample_parts/EE_EEAE.smi` | 8836467 | `2c4ab6ed108c7565705f1800a5461bf5d8317a1b9a1ab6b5ac7652bc6cabde3a` |
| `zinc/sample_parts/EF_EFAD.smi` | 12469300 | `6849ee60134b67937d0255c96dfad314c49c83b385ee9e1a57a1ea2ef9c254ba` |
| `zinc/sample_parts/EF_EFAE.smi` | 8708933 | `c5f92f8fa57a66c749fbb031766a8a6860f4616fa7f297f5e49a6e6b129b4a58` |
| `zinc/sample_parts/EG_EGAD.smi` | 9670175 | `bb5fae8ab47184cc9d099a383a30b733c28fbf5b5c754b8b35b9ada9b883f9bd` |
| `zinc/sample_parts/EG_EGAE.smi` | 7596851 | `aa3ce2f10b5dc2d7ea985faaf27603754fac30ed6698e6d6c6c47e5c365e6943` |
| `zinc/sample_parts/EH_EHAD.smi` | 3543516 | `ca2bca16b388ca458a3e61f6dbe196f874d4d16d105d66337abd25cbf23df159` |
| `zinc/sample_parts/EH_EHAE.smi` | 3979303 | `631cefd6ca08c8df4080570fe4eacef8bd41a79d88ab5f0644b284d42d13c1e3` |
| `zinc/sample_parts/FC_FCAD.smi` | 4910823 | `164d75d7293ce554304e425e941f77a08ae5b3e254275fb55958fa35bca8c12d` |
| `zinc/sample_parts/FD_FDAD.smi` | 10614910 | `8cc5870b68e66f42927a8e708759e9e5d04e740129b9bd6bfbb9801c39378d6a` |
| `zinc/sample_parts/FD_FDAE.smi` | 6296416 | `521fa226a90f812e57ca4323ca5b1d431b65098427c8775d65ab89ec1718b72c` |
| `zinc/sample_parts/FE_FEAD.smi` | 7176186 | `97374b427d8efea839e8c7a046b1a60e0d8360d9f315121d1042959e6e64e72c` |
| `zinc/sample_parts/FE_FEAE.smi` | 5008192 | `bbcd4fa58c0280f2991e7e42905a5dc004d048a683a6dffb31bd74261a8820d1` |
| `zinc/sample_parts/FF_FFAD.smi` | 7534153 | `31a48ae15d17ff1b38a54c4fb4937b62065dbf11629e273fa832c8eca0578f61` |
| `zinc/sample_parts/FF_FFAE.smi` | 5970929 | `cc60130ab9424b9ac482aacf9336231273657f91c4f8848ee4ae803ae8a686d6` |
| `zinc/sample_parts/FG_FGAD.smi` | 6942107 | `6ea408316d84e7fbe4d202724cff5d43badb3b5d8bba60041055c2bef1a280df` |
| `zinc/sample_parts/FG_FGAE.smi` | 6198948 | `0cbd3c0b222fcf9b24e7bc5e002950dddac4c39566216161ca860be58405f2fb` |
| `zinc/sample_parts/FH_FHAD.smi` | 4680712 | `c690c6279c99cb7a91d70ac45ec8092d611346eb9a09681d7861ef56981459a7` |
| `zinc/sample_parts/FH_FHAE.smi` | 5398984 | `e440fcb46cb54f667073884fcb51891506703cb49552516cd651c90233349eb0` |
| `zinc/sample_parts/FI_FIAD.smi` | 3205698 | `3637b1eda77f2fed3ffe8a04bd75d951cf04f79ffa42dbd4552380b87baf5144` |
| `zinc/sample_parts/FI_FIAE.smi` | 4161242 | `50174566c87f080422b51827a6d40969d548cc7b1f098e18509236e8b0f08680` |
| `zinc/sample_parts/GD_GDAD.smi` | 7288273 | `95d114d5d6c43c866d2ca1921dc4a44b96719e54b1dc1d9984743db3f42bac7b` |
| `zinc/sample_parts/GD_GDAE.smi` | 3992641 | `2edaf5d761849db451d3447d9b59cfeeb3d04a70f1372ea3d0b62bcc52d5e818` |
| `zinc/sample_parts/GE_GEAD.smi` | 5474248 | `70fd7bffd747298095461bd52d82a73764c3be75c349ca8d3bc66437ce1a7892` |
| `zinc/sample_parts/GE_GEAE.smi` | 3510437 | `58a286f81e94852ab79ffb5ac3e7e5df70cda311ceaadfcb993ac61acb2f32b5` |
| `zinc/sample_parts/GF_GFAD.smi` | 6226577 | `a3797dc60da9169d45f1acf0b560e24cecd412975f7df2d2d81d549353a0ad72` |
| `zinc/sample_parts/GF_GFAE.smi` | 4466865 | `29e04ccaada5bbb663ee2eb2afbd5356d82a74aad46748561872f0f440104d0f` |
| `zinc/sample_parts/GG_GGAD.smi` | 6296172 | `2293457851f8386ca5fd5de8ba40801bff7dd43191fb712174803cbb13727e7b` |
| `zinc/sample_parts/GG_GGAE.smi` | 4929480 | `028c4afaf8d0babae872e2a8af244e546eed3dab91257348c4c8c7d4b1a21d70` |
| `zinc/sample_parts/GH_GHAD.smi` | 5422068 | `d9b09baf3c190e4cc05b1bf1f4d239dd244a55145541a486ed733533e3d87c0f` |
| `zinc/sample_parts/GH_GHAE.smi` | 4757813 | `606242a3326c5e76bba22ca68aebf2b2715adfb72c30122f402519eca100e5de` |
| `zinc/sample_parts/HD_HDAD.smi` | 3953713 | `3f7653c3f92f99a19a6b0e0efbbba3f58503ff1109e07a3935ffb1f37dccc619` |
| `zinc/sample_parts/HE_HEAD.smi` | 3374472 | `15b8792d878b5360861cd81d0b23a41ac628a5b7dbf7c133965a79442abf6e3b` |
| `zinc/sample_parts/HF_HFAD.smi` | 4223751 | `52a8a995e3f9bd1ad5b0ac61abafd846379ac276df6b416f37f89c1a21dc26ff` |
| `zinc/sample_parts/HG_HGAD.smi` | 4767595 | `cd85d263acb4240bbb773ff109eb6f448240d0b35437bb403d8cf5d2191e3c98` |
| `zinc/sample_parts/HG_HGAE.smi` | 3050154 | `92062e60e7b0a9f8cde1ea7f051a349ce00cd0dce18a040f6aa4ae0ff8bdbcab` |
| `zinc/sample_parts/HH_HHAD.smi` | 4679530 | `868ba5ac697423b351c4ad94947a43965637866acbdfd9424c9a3a7c81e63f00` |
| `zinc/sample_parts/HH_HHAE.smi` | 3199888 | `2f81bc774c228a6d807b1b95b7a23e909f411ea457b5ec407173f696877a6578` |
| `zinc/sample_parts/HI_HIAD.smi` | 4007468 | `67f4d072ff9be5535e7c2a945861a7ed6b25f5191fc267e69f65b912234fcb00` |
| `zinc/sample_parts/HI_HIAE.smi` | 3050969 | `fa5c6b283b6342660eb47a38f02f060ec2eaf446b5927c9ef46dfe007c73bb30` |
| `zinc/zinc10m.smi.gz` | 178711960 | `64984e98b31dc3c943c76ed07acc407c6877d3d11a110842be354f14de93597d` |
