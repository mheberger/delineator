"""
Constants for the delineator Python package.
"""
from importlib.resources import files
import math

# Folder name (within the user's data directory) to put the downloaded data files
DATA_DIR_NAME = "v4"  # bump when the data files change

EARTH_RADIUS_KM = 6371.0088  # authalic sphere radius, WGS84
KM_PER_DEGREE = math.pi * EARTH_RADIUS_KM / 180  # great-circle km per degree of arc, ≈111.195


# Drainage area above which MERIT-Basins defines a river reach (and gives it
# a unit catchment). A property of the dataset, independent of the user's
# snapping threshold (config.stream_threshold_km2). An outlet whose cell drains
# less than this is off its unit catchment's reach, so no upstream unit
# catchment drains to it. See merit_detailed.py > _is_on_mainstem().
MERIT_REACH_THRESHOLD_KM2 = 25.0

# Output smoothing (config.smooth). Rivers are smoothed with centripetal
# Catmull-Rom splines; the watershed boundary with Chaikin corner cutting.
# See smoothing.py. Values carried over from the Global Watersheds web app,
# where they were tuned by eye.
CATMULL_ROM_POINTS_PER_SEGMENT = 8   # interpolated points per input segment
CATMULL_ROM_ALPHA = 0.75             # 0=uniform, 0.5=centripetal, 1=chordal
CHAIKIN_ITERATIONS = 3               # each iteration doubles ring vertex count

# MERIT-Hydro flow direction uses the ESRI standard for flow direction
DIRMAP = (64, 128, 1, 2, 4, 8, 16, 32)

# Other values in the MERIT-Hydro flow direction rasters: a river mouth (flow
# leaves the land), an inland depression (flow ends in an endorheic sink), and
# no data (the ocean, and since data version v4, everything outside the
# megabasin).
FDIR_RIVER_MOUTH = 0
FDIR_INLAND_SINK = 255
FDIR_NODATA = 247

# If the user specifies to round the coordinates in the geodata files, how
# many decimal places shall we use?
ROUNDING_DECIMALS = 6

# There are 61 megabasins, but we are not including Greenland, so there should be 60 here
VALID_MEGABASINS = [11, 12, 13, 14, 15, 16, 17, 18, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 36, 41, 42,
                    43, 44, 45, 46, 47, 48, 49, 51, 52, 53, 54, 55, 56, 57, 61, 62, 63, 64, 65, 66, 67, 71, 72, 73, 74,
                    75, 76, 77, 78, 81, 82, 83, 84, 85, 86]

assert len(VALID_MEGABASINS) == 60

# Location of the megabasins spatialite file (sqlite equivalent of a geopackage or shapefile)
MEGABASINS_DB_FILE = files('delineator').joinpath('data', 'megabasins.db')

# List of *possible* output formats. Not all formats may be supported by the user's system
# and installed libraries.'
SUPPORTED_OUTPUT_FORMATS = ["shp", "gpkg", "geojson", "json", "kml", "parquet", "geoparquet"]

# GeoParquet output needs pyarrow, an optional extra: pip install "delineator[parquet]"
PARQUET_OUTPUT_FORMATS = ("parquet", "geoparquet")

# These are used by the `pooch` library to verify the integrity of the download
HASHES = {
    "accum11.tif": "4ab5350b819302be6bdaab32b7bb64b8209cfc430cf59adf60e0e80d36736aeb",
    "accum12.tif": "b452d3cb1d91db8682cbfe67c2919d3d3866fdbfee10d7635e21e69a6efe1740",
    "accum13.tif": "2b5f68bd010abd269b4b0e9431d30c09fb517ea7092aa49cd3daebb69c77ba6e",
    "accum14.tif": "ee9acf5bf5b85e862eaa2c234bc1246e7c8d5c0f1f8cb31d40c5d0cd8cba2eca",
    "accum15.tif": "8b66fac8ef03b2a93361124459bce4da3454129619e33e1fd4a58972eb7e5acf",
    "accum16.tif": "16c0b35068a19bbdc1871dfe517c744fb2e91f094836a2cf212c538a00833a69",
    "accum17.tif": "b10696628140a5e64976b5c037d4df020718f9e2d68abf3415ef6c1ec0f68c47",
    "accum18.tif": "e943e2751d21bb2dc27816dd211d45ba8f76127314f1b0a098cbabda0e1504a5",
    "accum21.tif": "83c720359f4a068ea672d23371083ccf0af65ab68a366cac06ba9c3ce8470ec5",
    "accum22.tif": "3f14c0a6f550a53092efdc6a514a6c971d60e8c961dd5c097a74c213a8b5d2a5",
    "accum23.tif": "d878710362fcf9d381f0044f9289f1113c8de31e62ae00e13f786f7f3724468a",
    "accum24.tif": "a912353c73aa3f6dbeb20ff945f5b3c072030eda0abc10da0a228bae507efff0",
    "accum25.tif": "4cf5bcc76d1937fb82a96ad027b44648302b851ad98ec581c1c3fa61376a9c89",
    "accum26.tif": "4e385ff52117a0b1a07f9aae32d8bfe9c6ed91f57427ca638509503aed87e776",
    "accum27.tif": "21da255545df2a2483c76ed8ace733edcf3e4dc4e1dbbdd58ab3eed7be564c8b",
    "accum28.tif": "5ad03c8bc5035b36a0a65383218d9d57055d00f787e231f34f201a62c9a06e83",
    "accum29.tif": "fd0bdb2297cbc93a897cd2d0ec7c8c61b261d10ee09d6578ef89ad3a5d105883",
    "accum31.tif": "9c12d612ef689a0f5894d6237a52eb7e1235a14c12b6db96969e50f93f026486",
    "accum32.tif": "16853c56b1ea4540f4ad0ad379ce32ddaf65ba38745fca53111310f69f7767c7",
    "accum33.tif": "333d0c46629b0bcf8626e62c1216f88208874b0e0a862f74a68cd5cb03bf09b3",
    "accum34.tif": "fe9304d7549f81f5175d4158dd0d6f9dce07fb115bb50f69dab7c08bf5c4fb6c",
    "accum35.tif": "dda742e61a1c68bf3283b32f8ea9e1b4cddd798d4173ccde465f88c7285e5d1d",
    "accum36.tif": "0e64566bcdec9cf3aa4541d74cba251d78f4d909a9f1e0c584f4d138a78c27b4",
    "accum41.tif": "14d865fc303ab3bcc01ee47783cfbfea0c3b6dddbecd1e1d5d329ead2f35fada",
    "accum42.tif": "e51347ecbf1da366d76e6ff7acaa3310ebfc7720d6ea76416da15b3a0c8b821f",
    "accum43.tif": "dd5cb61a0698cfbbe5cd021208e13011e7261132f17635a6f41eb1ed0e908e24",
    "accum44.tif": "0d94fcfbedb5a4f7d6669d1c12e898ccd1ba5a92efacfdd1d08c30569dd1e17d",
    "accum45.tif": "62cbf1fb071fe7e1954ddaff59fd317de0fea09cee6ff937ea9fa0d8764e5c79",
    "accum46.tif": "8bc04580b3337ab178f29b5a9fdc29163f23ad34cf9dca920bad9fd45201d66e",
    "accum47.tif": "3da680cae72f20a69a564fe26bb73c73a41e1abe0be7d64167088a896333438d",
    "accum48.tif": "7b32e079726e335ef869a60dab163333728878b9ca0dbd76d011610b2660f093",
    "accum49.tif": "7c324996a897f6b16c3459388a45764f5bb2ac17c1383ae55ad1bbb1f1a53cf4",
    "accum51.tif": "07e439eea3a3d784dd3ca01349fe17fa8fd6000b9969dd420cb166c763d5e478",
    "accum52.tif": "5963be3fe2811ce95de2b552f2df75af8fbd5bdc10e0911b4199f6e59609d52d",
    "accum53.tif": "f228bc2619a25608f1079aece342f7238ec35dc8b7159148d5a1b0c6054ff087",
    "accum54.tif": "7dc846a5dd17b76b295fc59a6356a2258241f09929ca5c29e3aae42bcc5a1611",
    "accum55.tif": "7107c73ed3b99ce8ce0442de5d59b0691e7ce8a6a927f510f0366d83b3556bc2",
    "accum56.tif": "b312cf3084ce67cf3fe66f0a89c3db7d015726d50521981fb285ad22b9d6b551",
    "accum57.tif": "5c60e91f001b09b11d514421d79484f0b358df14afbbdaa55d3078d7332c0ea3",
    "accum61.tif": "61803ba36a3bdd3e3ef9809e785564c6f09be73f654b19c673b9885be957255a",
    "accum62.tif": "1b82d7381b8e49f153e311876d456a8b88c321bbe3e2b53270b3cff8b2f53a96",
    "accum63.tif": "6e5d3fb94cc1c41f8516cf78da0e6bd8a740b7e09e6fddd1e7fe117097bb66bd",
    "accum64.tif": "f828228ed13cf0fad309ad69ebdab095c694932a814919ab06109c56739ef929",
    "accum65.tif": "7c723d507697d6aeaed812b88d1b4c85a02941a46861d283b25f8f09a2ada055",
    "accum66.tif": "36a6472b9b319f1cc6e65f0f04915ab8d6f9975ac8c1cc37f82789ab7678b70e",
    "accum67.tif": "49d8fac44a851f60b3eda353989cd1e1026d5e2c57be98aab1743bf511112e10",
    "accum71.tif": "c4e9b33b7114ab08bcf821120d4c8379136c67b958c199404d2b787242f688eb",
    "accum72.tif": "1bd1a4278124ac7f80d17ac68fce2ba708a378383c453c4fc0e9869acae28fbe",
    "accum73.tif": "818eb5fbd88aad2b2e6b334adf5e996eeb10949c98145d78b46a1c2abb48b8fb",
    "accum74.tif": "307ab81ac36fe11316e97fa9cb83a9aa813fbda79e7e4557cb1c525e34dc263a",
    "accum75.tif": "68b1bb70c472b3d011f50b897cb4a0cb0af478d47a252898bc8266dde999d69d",
    "accum76.tif": "49b381dc2d697e7502bf71dbc4fa900bf62da3b119eba41b847b393275533b26",
    "accum77.tif": "0480a30f96f494fc8b370d5adf6d0ad6daf80a8765c6ea0e0c090cfc7793be5b",
    "accum78.tif": "8a15ad80dd37c6e14104a4106f570775a90accf1bddb8b273f20f95377dc5125",
    "accum81.tif": "eb1cea497dba536c0586e9895d9ad20f35ec870ff1c1567bcdc12aefca9d76be",
    "accum82.tif": "72ffe97326beaa5d10aeeed28c380a2c4881fca8baca48384c5fcf384aad4594",
    "accum83.tif": "77faf1f5a9e756355dd43fe9cbb761ce98744cc8201c59de800bc03503b14521",
    "accum84.tif": "bc4b0e833dc7216373c1e18cce9dd37390bb9d28b45a404bae0457d8d70c9d75",
    "accum85.tif": "8bc3a84697e5f2c80b29ab06f0939530e05b2092b132c93b067f838938aa88de",
    "accum86.tif": "a2ee6f46e9ed281b8a063ab2ca92cd79c0fdf58969b0ce8a350c547d353c4853",
    "flowdir11.tif": "3667195d7b3d50314db485c29c3b6cb07a949479e10bd937436533fb9b0ccda2",
    "flowdir12.tif": "976d5ab950df32d859791fcdfd8e421aac171a7a5836b7636f4ea902a83c2b55",
    "flowdir13.tif": "cdf53c8dffa4e27fda3cc2aca5a5f92faeb4cccb0fdee227f2f648ec49bf4431",
    "flowdir14.tif": "da6eaa49786a5a908cac75ea5482a2a424d09d24d1500b623f7e3be08bbaa6cc",
    "flowdir15.tif": "86134a09bec283d856a8bc1c33b82f70db0be37976201255f7c8ee63fcee1aa8",
    "flowdir16.tif": "a8ceab4a7cbbcc9727ee280ec17c1eb84f86e546af7f6f4b676fdd773630315b",
    "flowdir17.tif": "465566f5b4f040445e737e72e00a656549acb39c29818d740e2fd3118da16372",
    "flowdir18.tif": "04a2b553840fda9d463274e6b4830036da60d1aa0eed70328d6c98c48ef3c95c",
    "flowdir21.tif": "f612e84d07d3547835643d1b4dee4d195959d6e536721579294dcbd418004f5f",
    "flowdir22.tif": "d057f2b320b0c6516b8dec9f97f5937cbb2fa2955736f8603e8db3018199175e",
    "flowdir23.tif": "95fb31283e4815910a8df311b316429c072a913c502b718aaf92ab528e05e679",
    "flowdir24.tif": "68b617f66793c0c62cc4dc26d504ff95271b8666292d44a0132577814a47c8dc",
    "flowdir25.tif": "bb63f4c64a7f9b001dfe6686a5320d5eee1c9dbd471877e30826030da45e8ac1",
    "flowdir26.tif": "e333425cd88d31d519f36c63e76d62c64ff7a63ebcaa97b220bc72090a246ecf",
    "flowdir27.tif": "cb52ab02276a17a856689f2bbd851b08ff6e052f48aeda583ae26975c815b0bc",
    "flowdir28.tif": "3ec5bb5aa029edc699aa31a967d832e9ff591a97c9279297bd2e6baf4bdd932b",
    "flowdir29.tif": "db767983a08336e803bfba1d9c87a63786acb7ceb5c736fac288b9d8752991b1",
    "flowdir31.tif": "bfa58944c87a30230fb5923f97ccbba2570957147f6576cbf751cd1dfc885379",
    "flowdir32.tif": "12d3bb126c454278f901f1ca8f77747b7526063fbbfadb254be2a6a6549c7b0e",
    "flowdir33.tif": "e5ad0989b022aa48b3ceb451c41e8fcb55d05ba046d93e86cf057c92786724fd",
    "flowdir34.tif": "01ff2757e8f85fb2ec7a85e719fe2a615c7cd17c66fa6574a0607c6a13e98998",
    "flowdir35.tif": "8c59ac40a584e977a4f3a6865641ff22b39f0008bedd7029572484c7de2adcaf",
    "flowdir36.tif": "542f23b20323f654be68b8024b52fde33bfa300f8221762915baec950450c07e",
    "flowdir41.tif": "7ca7f6bb5d6bcca3d0ab13161796d852353119dad8f941172f7607e8097a035e",
    "flowdir42.tif": "f747db85b99dcdfb58822a4b857561f3046adddb9f87d987853d51587acc13cb",
    "flowdir43.tif": "047fe9f99780f104e0773b1e15b62595301d2164f0157bf84b7c1e26952838b3",
    "flowdir44.tif": "6dc9b98b3dcc5c1d08f2b264d95f2364385e6788e9bced7185093ef9ad2dfff0",
    "flowdir45.tif": "1030461acf70a69bc146f5872070efce082f1639cfb359a3a7d956cdee7e43aa",
    "flowdir46.tif": "7bd659709f5b0eacd643094210a3107a8199f4553b9426a610730cb1bb6d764a",
    "flowdir47.tif": "1197b358eb4dded8f8d6bee3abae1b143b4f8249e327f6986a820e45ee1d89ac",
    "flowdir48.tif": "d3f3984cc5114e67ef67ae848a5bd1a8fd73171aae66f57d73f4e538d88bf70b",
    "flowdir49.tif": "1758af44f84cb884c66063c0733403fef941ac025165bad44362fb8096f4bcb4",
    "flowdir51.tif": "36be6eedeacd0620d9483d389f5bb26afb6dffd69e80e42581b1872174a68cad",
    "flowdir52.tif": "4b98ef075358a82e351d4135766cd03336fc834b6d7f56c12d457a8e8aafd5f0",
    "flowdir53.tif": "65583d9d96a3b420a337204d564ff3854991074a0030a7e35c9cedb24abc8c74",
    "flowdir54.tif": "ad06035e4fb20bdd0b296897e1391ecd0be391ca35b96b9fd6847a7b86ec4fe8",
    "flowdir55.tif": "61bf3dcce2a2a705643873faefe82185d95e4c7a77573fac3ce8bb3df7ceaf37",
    "flowdir56.tif": "ce84d8698a2ea428a61b1f9e6386badb96855d928e1c28f3fb15d93600e0ccbf",
    "flowdir57.tif": "02790c05aac5c1b0677b3d58462ba8a5797e56eae13ba16a2ffb130a932bd50b",
    "flowdir61.tif": "03dab1f09704a421f7868a18d2155d6d3dc8e71e00a51615fa99266ce3fd140c",
    "flowdir62.tif": "1d3e915193681a127054443ca19c56f4a19951a74d497da87a86eb7b3ccd2974",
    "flowdir63.tif": "57bfa2e3f1ee800b4bc36de6c1137f5e56844a0e76f6c9f6130c6f3bb3925977",
    "flowdir64.tif": "4f4d8282e151aaff04bb4547424093ad39f376f5fb4a9e4bea57062bac3ef2e0",
    "flowdir65.tif": "bcfaa7fdea547bdcb1d7b8517b5676c3ae38ee4e3dbf2a7ad33712406590931b",
    "flowdir66.tif": "c2e2f3491ce7bdd5681dbb364e4ff92c248a2d6d6c6a1f4225619e7e937b15da",
    "flowdir67.tif": "31675001740f4c12249b7a3417853fc4e948f5ad99aa256f6f426935b65e90f1",
    "flowdir71.tif": "346c1ce042f50e9e2f5d8779c3262bcf4d38aa484fe238cea74b3a084ce92ad3",
    "flowdir72.tif": "0a21c67885b88a334bdae63fa0b05504e0d750015d8740c601be32386bad6fc9",
    "flowdir73.tif": "29cb478ac82e66b1ecdd764ec0ee435bdac327e18010982f3d74e02908139443",
    "flowdir74.tif": "4a5fb5e1a965ee449403066179ac16738381c5ee4e94c5bc891a5016dc5af176",
    "flowdir75.tif": "440008562ee013e5821ddb9c3c6e4a28d302be5aee7569feb9503503c4e69328",
    "flowdir76.tif": "67a9571c01df3b73883350f34eb81f4ef747ce89a1e07fbf984620a836ae405d",
    "flowdir77.tif": "040be29a100953dcd80007fa2d186979b3afb0e4f9934280a3a6ec2e56b72652",
    "flowdir78.tif": "cb479d305c15f7128bc944441e3052b8bfa8e639a26bc4addd5ebb12fdb86482",
    "flowdir81.tif": "38e2cf8a206df3ee6de4ee7a449e428a4e5438a002bbc06019dad6012615364e",
    "flowdir82.tif": "8963731f4ea7bbd50a9fa9171a88f11df10f48ecf3e99981dfaa39bf88bbbf86",
    "flowdir83.tif": "2399fe37223577182125f042c7711003092fbf9759114929f33be71891519b45",
    "flowdir84.tif": "546ac07ea30a610d9b00c56c4cf7357ffa0d903137651f2be35846cc29e14620",
    "flowdir85.tif": "77c271223488cdeff6b76791b3f72f6b8e8c3876378d9390d531a48cef4eeeb0",
    "flowdir86.tif": "57ed1b4ee5fa062b216e09c719fd718e51fcd8cc59c2b407fac296316cdbf3fd",
    "basins11.db": "c06c4f57bd7cf39a201e10278ed55155809969e1bd7f74b53080da51721d0f2a",
    "basins12.db": "93f12d4ace0f6f4c261e810bb2c7c1bac6f5cb53ea2fead5547f715a2324c851",
    "basins13.db": "2e626a75887b650def634d7aa53430c497ad818844ac3ef1a7e6b3b5ba803fb4",
    "basins14.db": "d3635e4d61612de63671a7b5947995a5f1916eff2863490f65f597adce515df0",
    "basins15.db": "2efb717002c1ec96517b2a3d5e52545fb3bb69132fe32a7ddeea22a6fcfab14e",
    "basins16.db": "3eace67025ae952510da944a8c1a69f379596ca427357b7221db22971c7e3aa5",
    "basins17.db": "9db4c178db92ea0677b7d791b75a0663087b601b036433776e60d2943fd1b643",
    "basins18.db": "a1e2f134b1c47b4cb0c53acffd90b47886e433de7cddc689e185e77691ffb0f7",
    "basins21.db": "2bceb81b9aa0dfa44b27f2737e27f1eac5bf327d162e462bb14c643e442e0542",
    "basins22.db": "a35f97e19857fd1ad53a445356202b4dad60ab06bac19b225411303563b48573",
    "basins23.db": "4aff051a3f67856e283241ca6553a3fcf64dd5590a97dc731d6f168c0ebf8c4c",
    "basins24.db": "5b960deae3d817e72861ec3a6b55041d8c69895f41fce77c1028ce63fc967ffd",
    "basins25.db": "dd633827ad18060d1e39a2ff034c8ce9baba42bec190d603cfb1f95ddbe32fbf",
    "basins26.db": "80a23ac3e54516ab2912271f338bd8c01c643afb24f97b554961bd3323bfac60",
    "basins27.db": "add30adab3fb2c86d78db9c44b1d7739dd94369528aec3ad011a4d6a73f69f4b",
    "basins28.db": "664786ae0e39d2c6cbac61ac1cb83f92a0071b5313d00f94d0b8ef897c7d47c6",
    "basins29.db": "ec23d3b7d5820bdf5b391708443ea1bd6deb7ccdb33e39a494f6e4d809a6690c",
    "basins31.db": "fa3607e7c87bcc1bdb4fa980718bf651d76c62bccf9cc9b63e91dcf743fcba66",
    "basins32.db": "d33923518c07d93e3f5d0c81a7c4bfd00912993bcaaceb4a721e3a545e4e7f60",
    "basins33.db": "7355634d992819d9f61eaf367d413222594cf7b1d05556fa145057a97ef0ce4f",
    "basins34.db": "4858ad3d70ac0a475c192945bbb7786b1d2e9135bef0917fd2811f6379846946",
    "basins35.db": "a491a8da413c83a17fbfec2ea3f290649d4e503bf491496ad16d95baccdb0192",
    "basins36.db": "f100304e5870ca7b5c5e14b808ab82fb180232e5bd7329243b35cfbc520c12d6",
    "basins41.db": "9b255b716e6f537deaae52dadf13b091ec587b95df15037d41778395246bc4e4",
    "basins42.db": "932a7cc9f1a614445176c2c433ac7a06f34a6985f6d3345e5c794250e75cded0",
    "basins43.db": "779f1f84926b45c81129f3b852b4d700fa01e8ac0ef1b9996168eb4e2f3de212",
    "basins44.db": "39ee2c0572fb3583c778caa96db6ddb8b65862b92c21f6112af011ada9e5d10b",
    "basins45.db": "be7a6f3380675c96e9355dfb2210c30925660b27f581297a02c99bff89d08812",
    "basins46.db": "325ccef51006285d2b3952152d41ef5170174ea6c6a0ae08e09dd286fc5c230f",
    "basins47.db": "cb35aba3b31ea7b290fe33a515f45b90b159048d8928708f28f356cadffe9a89",
    "basins48.db": "50c759cc75487c917f5a5736c477b60427becc7e66a1ba7d8e6d4464f41ebf6d",
    "basins49.db": "a87df839dbc662ee034fb921b6e83a10c670492bc09efd2208bbeef0b83f0776",
    "basins51.db": "7012556ff692d2915fa6aae4a13a0a8de0e104604436e4ff24b05dcf11eb4749",
    "basins52.db": "d9fccdda9ba1a02003cf207eb812a238c1925b3cc00496960050f241fed8cc41",
    "basins53.db": "d6cbee1b7691eaf89594a0cc0f175cc8346a758907a853cc7e11ec0e6e6ce019",
    "basins54.db": "9eec0c8aab0bf39ea1ff6df25f3177b5e0dbf83ce76bb404fecf019a2dd1a800",
    "basins55.db": "b42a3704b26c8e70a37a27220f043f884f7c2244b196a27c9ad4c11ec8403d8a",
    "basins56.db": "5e8d47529f56755b1233dd3aad4cc3e40fc4aa8f4888cc4e47168686d2b49a91",
    "basins57.db": "407bab5ddc877230e6f2de7bb8b0ef859cff949ef694d1f926532db4a33b8426",
    "basins61.db": "76931dd856bd26a607c499567ea1583f4fbe44e9469071a0ef3c402894648439",
    "basins62.db": "4846bf3991458b6ee22a81e4e322d03b2a8e5464cd387b685b278c9a6e0e2f15",
    "basins63.db": "00af7344e895f3b7c006c66bfc38d33991b5ed35b2a5f4bf942f325587ba1c98",
    "basins64.db": "b8a2f025bc08c9a99c2848ce3526b8c6ba6f31c445e006ed414339afad1e32ba",
    "basins65.db": "16fced737b1e94862939635c72ab03752d1f0eca2d0d72b076e9fa8f818a5b24",
    "basins66.db": "1e0268e1befeea49bbe2e7b0bd36b929c5c42b709746273a0f88271313fe7283",
    "basins67.db": "a1c07363624c18bc4b031ec5e8b53b71d3a3933ad84448bfbc4b6bef8580565d",
    "basins71.db": "6a058b6e3d17f1f09c454c556e9b9dd79e00bc72751d4c9b4a306383da53ece5",
    "basins72.db": "c1a7e99bd5d1bd26a3426294538f186bc7510d07b2efb1cc3437a84e9e653d90",
    "basins73.db": "566f08776808bec529fef0d3576e00b4ab50f3fae13dd575e8f9eb5dc9f5526d",
    "basins74.db": "82e9415362ef7d6208e7e3bb2579f886820fced67c054cbdd167e6da0d636cda",
    "basins75.db": "90ccfcfd24d8310e1db270c85639b3517a4643579a7afd9119774aa1926f9cf4",
    "basins76.db": "8dae5257ab1472da992d3c3bd53a8fcf2a02b3f58bb272995dc65e3cf988a156",
    "basins77.db": "7ca7db49afd86aefa64e1e8a11b3c50b5b22ce6eb89de4345d54d5cec62285a8",
    "basins78.db": "76cdb49c453e9e4b7b3124215dae1f7c5c3e1a64fa8e77e54c0e64bc085a216e",
    "basins81.db": "ae0ddeba9023abb4d99f1df32c012cd4c7123ba2edb32645cee97ae9cfac10ce",
    "basins82.db": "e185588c7de1cbceb7df3fc7b4b64546e19a3f59fd9e85db459ee0cecc8354ca",
    "basins83.db": "0ef442b587d3d23206b75457bde0bfd8b21062394e0f1b0e2a2bec0790f13ec8",
    "basins84.db": "bef500fe42c69f06cf93cc2f7849576aac7b0051633793830af7e73b9a7f74bc",
    "basins85.db": "01016e033334b8337c48a848db0862d0f720b46a82368bce14ad9c4aa8922d0e",
    "basins86.db": "bb1c8c0e6692dd89c7f543d71353538122a0776eec16e8144ed82316aca1bb28",
    "rivers11.db": "3453bd7319d92d4a5e5db15bacd201e43da59d2e7e50ddbad27b720482981cb3",
    "rivers12.db": "64aa8f5d6c17c7a4cd02393fd4fef5938ebef05ad205b81a414b6cd9ada6e7ef",
    "rivers13.db": "443f945b53e4c6aa147ae5e405f221da39c00c3a2de6df64f666997ae49a0371",
    "rivers14.db": "147015eebaba09523548347e99f2f4815492398cfd0b18b70f35cdb9e58d6572",
    "rivers15.db": "c1ea3e82fdc66c771f15a09e50346851e4a6b8b2bcc8d53af29b9e5e5b6e07ef",
    "rivers16.db": "1373fdbbae831439896ef71db1977edc9c51b223799a2f526465e376dffb4f16",
    "rivers17.db": "5113d5678fba6b9487df5400dcbb1869c73bdc972bbfb9258065395f73a3ff37",
    "rivers18.db": "2e6fe35ed57effdd18698ec0d0a27955e58e43f616adcb985f4719690f3d8e25",
    "rivers21.db": "7f4421a0f115a0f40bec5a5cfd2c99f9a47d98b7e036306297e20776fc4cb79f",
    "rivers22.db": "fe843a88003137b49bff6f938f95810c41133a1e153bbe0a55ac5ed10436b9de",
    "rivers23.db": "6af5a015648084cd6cbe3853a43bc5845d283f6c283c5fa3e8bbad522d2aed68",
    "rivers24.db": "8801a20c512c7eb423901688df9e32f92521e51dd1357d09ff8494ca1bf64b66",
    "rivers25.db": "79ec93ed9db936c68762ddaa6f3b7b2ec1ee457eeabfa0f5918d59a7b34267e3",
    "rivers26.db": "88272a36c9583724b68a8e3bbdf98f67145797b46222b7bba82f69aacdd21c48",
    "rivers27.db": "2f6286bfeb52a4c925ae6a018d39c5666c3ca098748897e97ec9ca1cc3d7f442",
    "rivers28.db": "0efb1d0b8c8d2a905f692cbe1abd36270097fd65b887b669757a0baa4d1970e2",
    "rivers29.db": "bfb965549ba4d2d97c94fd38be2b9492c7d67e61992748ed7aeec6eb140b1d3d",
    "rivers31.db": "27bf5e645c15fee2a0afd2b817dee5fd5dd45126faa41d15ea0532fbc92ce93c",
    "rivers32.db": "efd5a6b35f0c0e353959cefa46244e3cc8115558be578751baeedbcd06bd1ea3",
    "rivers33.db": "ea279f3905cbb72fc070e83510200b5499aff384a882004d3c192f238b64cc46",
    "rivers34.db": "d963ab275244d35b2c22707d9a6837dee433ac9fe6f8564c92a64b8148a1f40f",
    "rivers35.db": "01a47758fbf5f654cd7a9920256924e26d6a393ecd79493e5dd61320d3464683",
    "rivers36.db": "65e51bc211c5fd4e42a4a3a24563502ae01882103e2f16938a5db754cddd0c61",
    "rivers41.db": "98ff78382525d9b5580087d35ef8e219c90f28a91f1b65a4ce59678518a25b11",
    "rivers42.db": "6bf81c90df82d3e599fee68e0cc956f60af798b2e32c299457f10a9e235d7ce9",
    "rivers43.db": "52d9dfb7d935916e12bb07ca5260ab75ad56d11d7e3a703249baca8aab2f19fb",
    "rivers44.db": "b14f2fe119f15390f4dacae0b0892647784a870023bd7392483e312aba35d7dc",
    "rivers45.db": "4e62d78d43b2b9abc3dce0b08c2096d7ffb90e8a65acb67fc8531176b7d3bff7",
    "rivers46.db": "f96c83c8f0beb2f7c03acb0be53174b1f8954156f37843db3e4a69660667c9ca",
    "rivers47.db": "26fae036cd7e1a80d4660030f2848d777b32e59f44b877593371e78878de980b",
    "rivers48.db": "3ac4ffdec4c48150e716f557a126d94a0623e79a6dbfc5ad578943e9ada9045f",
    "rivers49.db": "4d1a4e37db8f927cc058d74ba31e5e8ee4af66e8c18651c738bf46a117e8055a",
    "rivers51.db": "309585a44b02a332cdfbf60d02a5e7977bbefe4d91bb9817c62cb95171a5c9f1",
    "rivers52.db": "8af1e9b18ca0daae8f00f975fa537e4d2902354bafcf5e7e98a20ac321e7dc1b",
    "rivers53.db": "d2dd36686e7c774935dfeb73a41bfe1dd3b7fdc30a574c719a78b197dc83e10b",
    "rivers54.db": "9795d751304e7628e9d30c217b5df9eff29a95e2fb8ae0ef28325788ddb10b8e",
    "rivers55.db": "47cd57b18766158c1c4697de92c02551a08686152b56a4f830347bf37f0ce11d",
    "rivers56.db": "eefee16bdc888a28fbeae5014447d7a3890dcaedf4b677c634c1192354fc3ba9",
    "rivers57.db": "d149e92d479308ae7950cb0026a7a525b1cdc45e0df66d38c2aea3d4b41532e6",
    "rivers61.db": "27d548b954de69695849a196a1af9402823b9ebb9af985d98bb0793903f42880",
    "rivers62.db": "87a83c98e1923fdb7678ba602bc45e0da025342694ba51844c01a60427b5686b",
    "rivers63.db": "cd53cd19e3c2c918283f4b722816281044ec2f236ba819c66a6030d3e4c0e670",
    "rivers64.db": "60cf003030f8495d1ec975104b2efcd5ab8608ac4cfcc660f402554e037e538e",
    "rivers65.db": "8c91f9702c6114aefa7d70f910a0fe6d960b6545596254b96404937dd3ae9cc0",
    "rivers66.db": "f6f8196d670b2b33f803dbf40c62235e9a3028ddc9dd5125200db6eeb692a6e8",
    "rivers67.db": "a861401a374dda1a015b83bda4a9c025874a012931e4a7cc3c49ea98c50b5507",
    "rivers71.db": "9e4438578780a7373337a2502f1a191915a5851a137b129d74e52163065c22d4",
    "rivers72.db": "f163c634a5fd771d7c305898f7b9fb08880d611a1d1a06badcdb6132f873a90b",
    "rivers73.db": "93ea0d51062d0212618b87a518e570badea5e31ed99b6e2aca8db8b1ab4793ea",
    "rivers74.db": "b5acd9f19fd60bdd8777fa47a118ccf9e2ae0773f56b7b8d1f772e190ca622ba",
    "rivers75.db": "ad296e57ee1635c1db370e5793f1fa5bd4863c3751fb7bdef35aac6c26d8571a",
    "rivers76.db": "195a92f28f6d82be49e061145a7437b894ecdc3c6daf373912dd043ad2a0456d",
    "rivers77.db": "8190fb5d074b22d2f5b97ea219eb46dc9a2d285f6efdfd915fb5f4c37dc8cfef",
    "rivers78.db": "36d007a31ea1ce10f402888ac4539f32e6485d153fa1f23f562178d23f5d57dd",
    "rivers81.db": "6504410643d0dc32b12cae0376ff05751d5426c941c93d4d7b2877dcbef484ff",
    "rivers82.db": "267333cc654e59e9b4fbd95c399b4d266a7e1c00596b74c390da1010cf65afc4",
    "rivers83.db": "28b8004512ad422c8e3a7dede17da6894d7204b5c3d5e2513ba3e00159a02803",
    "rivers84.db": "e0beb876d83f1f33d1791cbb670c2c5482154347c1cbca9184391e9e52ad95a5",
    "rivers85.db": "4ea0b57dd23ee140af983285543bfeaed5152f7e9eab87ba8e91213cb098aee5",
    "rivers86.db": "8a7fa63c8f90307b38ac3e2041fb0c9342116b72568341029cc1bc8a33df31ee",
}
