"""
Constants for the delineator Python package.
"""
from importlib.resources import files
import math

# Folder name (within the user's data directory) to put the downloaded data files
DATA_DIR_NAME = "v5"  # bump when the data files change

EARTH_RADIUS_KM = 6371.0088  # authalic sphere radius, WGS84
KM_PER_DEGREE = math.pi * EARTH_RADIUS_KM / 180  # great-circle km per degree of arc, ≈111.195


# Megabasins that continue past the 180° meridian. Their data files store the
# longitudes there as more than 180, so that no polygon is cut in two:
# easternmost Russia runs to 191.0° (169.0° W) in megabasin 35, and the
# Pacific islands to 254.6° (105.4° W) in 59. See spatial._data_longitude().
MEGABASINS_PAST_180 = (35, 59)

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

# MERIT-Basins has 61 megabasins. We leave out Greenland (91) and add five that MERIT-Basins does not
# have (see data_mgmt/2_catchments/build_megabasin.py): Hawaii (58), and the islands far from any other
# megabasin in the Indian (19), Arctic (39), Pacific (59) and Atlantic (69) Oceans. So there should be 65
VALID_MEGABASINS = [11, 12, 13, 14, 15, 16, 17, 18, 19, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 36,
                    39, 41, 42, 43, 44, 45, 46, 47, 48, 49, 51, 52, 53, 54, 55, 56, 57, 58, 59, 61, 62, 63, 64, 65,
                    66, 67, 69, 71, 72, 73, 74, 75, 76, 77, 78, 81, 82, 83, 84, 85, 86]

assert len(VALID_MEGABASINS) == 65

# Location of the megabasins spatialite file (sqlite equivalent of a geopackage or shapefile)
MEGABASINS_DB_FILE = files('delineator').joinpath('data', 'megabasins.db')

# List of *possible* output formats. Not all formats may be supported by the user's system
# and installed libraries.'
SUPPORTED_OUTPUT_FORMATS = ["shp", "gpkg", "geojson", "json", "kml", "parquet", "geoparquet"]

# GeoParquet output needs pyarrow, an optional extra: pip install "delineator[parquet]"
PARQUET_OUTPUT_FORMATS = ("parquet", "geoparquet")

# These are used by the `pooch` library to verify the integrity of the download
HASHES = {
    "accum11.tif": "c305031b75edb5f0ba74b0553b58d95bafd34ce8dd6333d73938c1c144362f67",
    "accum12.tif": "cc925a9fb095ae2fb684532af28bef6a2e7a686546133214a83bbfff5bb57563",
    "accum13.tif": "4bb340b46e481bb4d56f6d3c8b82660e5d0a8c73e91f61a7967610b52dc03702",
    "accum14.tif": "910f1435d25ebdd9433171ff1d9972cb8b1008c1a61b3bfc852be7f0e7057751",
    "accum15.tif": "bc86df0a17d32c7f10585dab6806069f7aae7c8f69ce5f77570aa8e6acd8fa7e",
    "accum16.tif": "16c0b35068a19bbdc1871dfe517c744fb2e91f094836a2cf212c538a00833a69",
    "accum17.tif": "a7e575c7dcbee520ba0bbd98f79250bbda0f67430c710a0caffc456001bb8229",
    "accum18.tif": "8e3a0f316ac403c9354e2cab0ab6618363430e515ea319b43e4f6c4383837f7c",
    "accum19.tif": "bd6c6f2d70ba0eff1a233a0356c4d027747842fda0f46175409dd910f7a13d21",
    "accum21.tif": "42d0032f2101c3a90b15d9c52896a369a9b6d1c3483b6bc311a6786487ff60ce",
    "accum22.tif": "31353814c9677904b37124c1df791a2e9d572388abb8bf4a10680404672f7d35",
    "accum23.tif": "98a21d03b6afcaa01682416f9ec2ee48c0d8613209640a0570a052d55ff1f2a6",
    "accum24.tif": "af7fbd27fcdb1183c97f9236215d65a2e1ff55b45ba49fe20f90abc954690920",
    "accum25.tif": "4d6690fe4e32996ab60bc19444534a7c46776b905d9dad2fdb3e70d3e33edbd2",
    "accum26.tif": "aca194b665412cf325b09418caa0278698c986dfb0ecf09a712708f985cf2151",
    "accum27.tif": "7a9e16693190dd0a2c630583ad6c2a5f4d57ca1fc1f3b14d475a4d7bf8bd2779",
    "accum28.tif": "bc7d0dbb43e88f7ad16ae873fbe0b826250a82c3d5cd703a0f0c5f0a1cf9922b",
    "accum29.tif": "26d879101c7ecf7a8aab44f26fba932104d8f8ced2db0df2b306f3431434827a",
    "accum31.tif": "00e2d967cb264811e3d3b0b6625de6ac0db936f0ec32d8a1cd54cbfdce9d0c31",
    "accum32.tif": "d37a960f34aca196716317573da6e4d409db014fa3fa92b4843d648658f256cb",
    "accum33.tif": "e885de1c0c497104be0804678ba4076269e8751d79879a23a2d1db94f0247e0a",
    "accum34.tif": "9eb39322a9c08d505f5fbf42b1d8d7e65c594ddaa804a6da0995182f38df06b3",
    "accum35.tif": "18d671fbc54b01f5f90332dacacb6ad2d014ed082a6976103ac1e1d260469c66",
    "accum36.tif": "0e64566bcdec9cf3aa4541d74cba251d78f4d909a9f1e0c584f4d138a78c27b4",
    "accum39.tif": "3ff0d51bebf50d63345ba75cc0bb19337d09419c0bf54311099a91e48bf3f4ae",
    "accum41.tif": "9a9413facb011a45454c549b15cd0dca5ab452a00d0bd00f582971291b86828b",
    "accum42.tif": "33ed36ce0cbfab6c62b70af2a7781b0ba090fc7a2e6e53361d57e2ce759d2047",
    "accum43.tif": "e523290019d33614bdcef053c8b560f52a311c85c3116ff60d2379529dfdc783",
    "accum44.tif": "57342d68990dfd75fc6dd0c792a08b34268b9dba3658254aa9cba2b869f6584e",
    "accum45.tif": "6216d22735a00779feec04eda6ada85a5f416851a1e313f6eac977215398d413",
    "accum46.tif": "3836ff3653c8093b947dfc1edee24b05258929750f258e8902b25c1304952203",
    "accum47.tif": "dfb3ae593d32b3477a0239114577f2e705c4c75d5fd0e309aed8710ea15e7f06",
    "accum48.tif": "7b32e079726e335ef869a60dab163333728878b9ca0dbd76d011610b2660f093",
    "accum49.tif": "7c324996a897f6b16c3459388a45764f5bb2ac17c1383ae55ad1bbb1f1a53cf4",
    "accum51.tif": "1b98ab4b34d90a5bb3be116b5b8555e5a9018f9761bfa53665060e61e056bd2d",
    "accum52.tif": "457e317025be4bb66c3e745907897ef48f431b292c3927a8ba19bdec3952acd1",
    "accum53.tif": "a8e92223512edef2c4b584fb030dc0c88716058511003e233e8ac01cd7180d68",
    "accum54.tif": "775c7b2971086dd7cd45d961e0e88a3f36ae8c1837b5e0d91ba057bd021c72d6",
    "accum55.tif": "6643702ec3ac52bd81c6411d55e41b11c92f24b1827389b44481e23cbbbf3603",
    "accum56.tif": "4fd1f5c9c3c6c71ef433cb5dbd9648a790695a177eee75f25ba609dfc5728171",
    "accum57.tif": "2d2cbedf1fb3fc04a049e4efffacc393db99759189b321f248e85eb4ce8f554f",
    "accum58.tif": "5b51019f1bd35bed1a92dba41f5c503431d35ebbcdf2daccbf2b812341189866",
    "accum59.tif": "c7ef4ed992a87a3792f939dc202501db7bae4003ff05e4266f7082035bc15497",
    "accum61.tif": "e29b6ce4d41026af2b39386d4270ad02d56094d3f0ddbf511b130a48abe91ce1",
    "accum62.tif": "62640368ef36526a984504daa8cdc75d059fe7673c80714f11bc48cb4d8d957e",
    "accum63.tif": "1d5cadd0e12fe6b48f1c99c3ecce7196432ddc8dad9e114ce9bbefa0c5666e38",
    "accum64.tif": "dab3f933b89b8c5360ef831937060f6e3f34a23f58231cf45e5ab9736fe01b2c",
    "accum65.tif": "53af8bae8e077a9816d3196fadfaf355dff654cff545bdfffe711cda97a07990",
    "accum66.tif": "aae5aa5fe6a1fb6db0122819aeeb0df231dbb7ba69953e7454c4a8c8f8d34ca1",
    "accum67.tif": "1f11ad4c06de6cfaad5f559faba68c2ee3be58376a79712b555da5cba466867b",
    "accum69.tif": "0f16585f6b4e3bf6317ee161977924e4acd119cdba63113ba73399d36210dba9",
    "accum71.tif": "a24837a80ea0553cc45fcb73d434b0d33180d3629f8bb34603a2a2aef10ac950",
    "accum72.tif": "bdbeceec21c198682944c3d72cb6c30ce94d0ffe52a7dbdd12205466f3425c3d",
    "accum73.tif": "64f8876420c2d03358559419cf348103216df00f6560b30eac8cc769caaa128b",
    "accum74.tif": "c5a927a4527cb729647e86d933f4893448b7f00cacf1b316865491c72739272a",
    "accum75.tif": "bbdb90a4dfdd7d20b94a0e1cb0a561843b1e54d2256d3ef197857c6424215f25",
    "accum76.tif": "ff9b4b8a32604299bd4073062c15007121791af2f177417e2c71a69fd651b47c",
    "accum77.tif": "8134ad867ab3ddab09af711309b0228a513ef5c1f4c0edd0c025be1169867746",
    "accum78.tif": "cc41d15394620da968d5ec9acddfd48db0bd186632299b6aeec3c0c688ff755f",
    "accum81.tif": "fd6ed38a5ff94e266ddcc77aef1b0d2d47d78ea04910130f8b8d12bd59323700",
    "accum82.tif": "3576beee0729fc1a555f9df4ffc62515c36cfa3e410eea8696e3a2d24c4bf371",
    "accum83.tif": "3723efc277484ec0a0e1a3d134ba87fc5c7bbb3e026b6da4b08aae2c596feb67",
    "accum84.tif": "b4d57b075e34d7abccf7d84d4c581ee41f69c3a40ba66446924cbca419712da2",
    "accum85.tif": "1fff7d413ba087189b85da3a12053098a39096b104eb98b2c69990454bf86b80",
    "accum86.tif": "1726debacaea37c38e23efe3f83bcb3bdd270fef26ecbf772be6fd1f4c6aac40",
    "flowdir11.tif": "768071ffb0d1880e998c1b02d444cb64501a5477a1ddb814c3f2f8cb4a36c0c4",
    "flowdir12.tif": "2fcfa01481cd1b9f1711f7b802aef9991ec7c5b83cee676400477f836eb5c922",
    "flowdir13.tif": "a3d8f9a6caa3431541db30640c1621ad5a6349e0dd426ac8e7ec1dba7ae16871",
    "flowdir14.tif": "30630379411aac38f30ac01584429248e18306e62911ef8558aeb0684fe756b0",
    "flowdir15.tif": "de822066b7cd6606ea22c00e6de954843ac9d4451493734cc8233aecc957ef6a",
    "flowdir16.tif": "a8ceab4a7cbbcc9727ee280ec17c1eb84f86e546af7f6f4b676fdd773630315b",
    "flowdir17.tif": "8a1b9b2f5ef9e058973239c8d92666ec8f404de2a9b3590e7b9af73a6da6f19e",
    "flowdir18.tif": "a043ef4acf6ce4b82113a519e24c173dc1da85906d46dc635074b95d9dd79f57",
    "flowdir19.tif": "17f73acd51bf28cc85d1eb2ad89fface61ff6201b81db4fb8bfa1073e78f9263",
    "flowdir21.tif": "11a6a880e0c4b806d6dee62aec7fae9cf35e13da05b8dccc86b7113c00663283",
    "flowdir22.tif": "167b1be92edd9da5501094f9239447353d7da46f9d9ee39784f2d1c3e7c14a83",
    "flowdir23.tif": "560b90934bb3f7935d675624597bce6f35e05e3fc09d9ee922bbe39d2bc6bd9b",
    "flowdir24.tif": "ab3b392b89662ab0d39adaa83a23c97c5419e07c3472080f7a04d86a2c6af8e1",
    "flowdir25.tif": "5403c01b0e6ff998bbc7c1270fc9a5da561d598e4b3f5556ba8aae198497c6c3",
    "flowdir26.tif": "773be045a28be18e1e6517fb7f18204056f6380553af2cbbb56b32dc1a2af1a6",
    "flowdir27.tif": "b7423016ad979da3c227c5a760b47bf08c6be529ff812579bf5d9a62727ae730",
    "flowdir28.tif": "b2dce437c46c4b7025a66ac09589f0ace053271f789dc59216eacb8bbae13e2c",
    "flowdir29.tif": "43d20966cbf142374d81fa3083b5a1b0841e8a93b540006d54fc62961d36afa4",
    "flowdir31.tif": "837d988d349230ac47e3f9bac00aa58dbe20afe7a6deafc7af70d2a5b34acd80",
    "flowdir32.tif": "61e2f4f7d6aa0022ecb72335f39cc0be5551d6a237d39d79def5c474ef80fee1",
    "flowdir33.tif": "89a257054b4ebc94e41c93a4fe4504073a686b818ea924bfeb3719bb4b6f6ab1",
    "flowdir34.tif": "247fc750859a3417569317912c862a203eafa8557fccfc623d837ce22277ecde",
    "flowdir35.tif": "a22a51aaba942f4c52835d787f2b2acb483c9153dc47937ca5adb8ae190f9481",
    "flowdir36.tif": "542f23b20323f654be68b8024b52fde33bfa300f8221762915baec950450c07e",
    "flowdir39.tif": "1d03484066d418a05d08c4d59f0f280d7d9da205ee537b1f4939dc334b38aaeb",
    "flowdir41.tif": "86739441e51108588e3295feae5b5968f8e26619b49e0719f6777845508360fb",
    "flowdir42.tif": "8f5cc3654623cc57b6e2848fe665a98ba9bddf4dff43de70a5fafe78a482b7da",
    "flowdir43.tif": "33d41e4c609194007b4f8ebf3a658e0729df91b72ec7829971e6ff966d7a915a",
    "flowdir44.tif": "314b39bfabb9df48f5c304d8046ca8e04c022936eadfaeb72a94d340594b80bc",
    "flowdir45.tif": "aa98dca8e644f4c8f0a50606ee40d94bf20c103b0b7969b6f4fe4bfaf6ddac9a",
    "flowdir46.tif": "2262aee8039666b8967d53ce5d5af64439ea330257a0ab6a57bd3d35ea3a6f43",
    "flowdir47.tif": "dc954a2f8c1a6c8162eaf03d338a6e1f2d6d81ebf63786a4b3c06a9ade1a4c4c",
    "flowdir48.tif": "d3f3984cc5114e67ef67ae848a5bd1a8fd73171aae66f57d73f4e538d88bf70b",
    "flowdir49.tif": "1758af44f84cb884c66063c0733403fef941ac025165bad44362fb8096f4bcb4",
    "flowdir51.tif": "73138b4acad1edbe6572879c3d0a5077fae0f8998e22adad1bbca662271f9542",
    "flowdir52.tif": "8a41b7e9649bcf0e974d358ec9ae78b970c9b64f018c25f79c66713d99c76890",
    "flowdir53.tif": "206556b7f06ca1fe6e43cd54e026964559d5176a7b8f54fc04ee16cc759ffa8b",
    "flowdir54.tif": "55fc633cdbda237dcf4f9ab341ed8e153175a8b839105ff59aaefeddf7519250",
    "flowdir55.tif": "25f1ec4dac0ff116cd11a19706b879d28a54245912d017f2ff54010d40fc6934",
    "flowdir56.tif": "81c766892a427ef03208fbd15eb78bcb8c1f630db506be89872eaa236a30c54e",
    "flowdir57.tif": "0d55f314a7462f7d14dc75fa5b7ae5ccf7f12ee20957e044da6f1aa16b6f3580",
    "flowdir58.tif": "7d50a35c191f9bcf178d50bf8175318c0b770480a49592fe76440e6878bee8ae",
    "flowdir59.tif": "ae196ffcdd06c3b9b45012a3eb53eafdb6eb765b2e49cf93e54e98e0d7307742",
    "flowdir61.tif": "1a07ca3edbd36b84b6443694e6a8135871b43ed1dd55f7faa1e8f4bd1be712a2",
    "flowdir62.tif": "ffdf2f328b6121925a60cae190db9ed1c5c27a78c6f9dd42dea371e45803fde4",
    "flowdir63.tif": "46632ee93c1dfea4fcb683879c6bd427c2c39b9f0deac40683df76852ebc3f09",
    "flowdir64.tif": "51f3cfe6619be43489a25aaab0cf1f1ec0693912202afab8c5e0069658f4dee5",
    "flowdir65.tif": "56879525c83f9cd774ccbd07699da973276e2989af470045d17b799043a0ab82",
    "flowdir66.tif": "1b8495dc553e94de8a6ab6966087e12945964d608704ac83febf663ae7a18469",
    "flowdir67.tif": "07310b6b0555ef2bcc83e5f461c95e73b3106249e95e44fbf219d5e1044f7b30",
    "flowdir69.tif": "d1700f6f0173e4a2c1d5286c7d6e6f750d868bff61412ce71ff8cd10bdd80d55",
    "flowdir71.tif": "5043113123885cdde906221f6797c45eeb69710754c7247f9fc599ef7a3a9d33",
    "flowdir72.tif": "dcbf21aca87c6d1500259804d5680e1c95396893a9cb5b904ee1fc1500867242",
    "flowdir73.tif": "10804e5501979bf189575535fa23a6e99828f39819252350dc6a3b52a3477f39",
    "flowdir74.tif": "4fad55fc863463f9794194c018dd80dc977e88cf8425169806d796ed17dca11b",
    "flowdir75.tif": "8f8bb3f37ae66ae0e59b31b3f43db2521aa2d6340b5e9d252c186944e421e701",
    "flowdir76.tif": "a959721639e1662a43e7853aa15837fa6032312b303d7f8e708c46a593e7fea2",
    "flowdir77.tif": "c987da35f92352d65dd06d0371892951453b34821e0ebe59aa5b73bcbffc8f8c",
    "flowdir78.tif": "1a1215257bb63a4d3ef6574b5b99ed3b5e77f0b96256f28ae2966bc7dfcbd011",
    "flowdir81.tif": "53719fee69745d31db78a0f4150cd8838d6a31e0b43b5ef502a67bd34d7b1875",
    "flowdir82.tif": "602516a349a25c217e252a8b6cd37c2c1f0cc5986f577db34df48208dc054ec9",
    "flowdir83.tif": "e2af67ba73c2aeb94acc4cfd1cae60c17b83fb82819a250bb050f5292a5e6155",
    "flowdir84.tif": "075d08ce15b4394fabcf3e0c1a08ff19d1f16b337eb7792f98b21aa27e5e3be2",
    "flowdir85.tif": "f425a67b2a5bdce051ab49d46e9027916fe79de085e70c94a3497c953b6f81af",
    "flowdir86.tif": "4853c813dfd0f0d0bff2a27144f5c5b8714bf2903bf837a02426fce8d04a1ba2",
    "basins11.db": "1a2ee637cb1fad083c232d0c62f4bab1fbe35df0474d769af8d66c841b8df0e5",
    "basins12.db": "b571370885679c0a2f58399a128936a6a581c47b9f4c1596e174d0a7bae95681",
    "basins13.db": "2b88cfe72fd345605979e372cbfb062ba4aa8d68dce0f207c8f3196f42b82699",
    "basins14.db": "e73be7cc3a936652c3f95fa544ad2bc367c3d3d43b821af50e4bce2812c78784",
    "basins15.db": "2b8fba5ec5e12717fa475e559396d9370b3d8edd502cb49f4d0a23719a9d830b",
    "basins16.db": "864b521b24cfe3aae876acd792403d9f9133ac7dd3f5c757a87933de03cd267e",
    "basins17.db": "e57dedd97a2524b31125fedd59126a81c03e4691e2bc3ed70fc8b97ac5c7abbe",
    "basins18.db": "50c7981e84f987070eb237d5bf51fa397e48c2f85b9a9db58bbe9b06b8371f71",
    "basins19.db": "78b300c52060c96e74114d4f8306f2a3a18ff997fe2d1e93625ee6f98337e19a",
    "basins21.db": "fdfbea3b4b226f133f7e532b85c2cbd3fbd9359457f63c321322348ce79c825d",
    "basins22.db": "16fdbe570fbafdb25770777e5a7ce2bb484257bdae602586a258e7d9f2eeeb1c",
    "basins23.db": "539833075fde8a38d3db768f388f536215ff892654677755111be84713fb706e",
    "basins24.db": "fbe8f4950958a7fb15065ec41eb7047f27813777463dc6cc09e647067d778124",
    "basins25.db": "a92c376c4fb9791e443d177591e7834809e93eb4ad03521f5ce8d985e340539a",
    "basins26.db": "fe730a49ac39132c8d581e6af2cbfed0eea7b9b3035fdf7a0162f33cc3992cc1",
    "basins27.db": "754d205da11bbd9c73adf1b32fbfc9a73fca23ffa442f9fc4edb0d9cc0a730c2",
    "basins28.db": "2060a8928e8540e1c3b2a94209d6a7723e0f6d7f55ef07bbcd20fbc456ec5442",
    "basins29.db": "b1d9591a81848e41b361b23eaba83cfcc3d2fafa7b899983864ac000029d6184",
    "basins31.db": "f9881dc4c431dfd9bce1a34e45e0af4bf7ad652bdd8a87b741fbbc50e65f53aa",
    "basins32.db": "1812912078c23e42ae671405c29f081e74cbe1f5caeab08bdb3068811ec774f3",
    "basins33.db": "4ff97b29b32211d8fbb7c3d681b521a7b96860ee074b72138ec0c0a0a6dfd602",
    "basins34.db": "ebfe326a89db35ff37282e7f23f691fffd9efce6f0652170efef9d96494de18f",
    "basins35.db": "b5aac040c2e1761cb12ee3b0d76d65f77d83887f0cb474ea6743b393d9843215",
    "basins36.db": "b45e9875ba52cfa211d600d32003b04082cacab1f26d45f43856e86444543115",
    "basins39.db": "40c3be4fceb490ed08025a8488ea3b472187ff572c00efc01511258cc88b10f7",
    "basins41.db": "11f9b2761df568fe840404388414aa15cc63d2bb63249b4f7cd62e510232e6db",
    "basins42.db": "9f94fc5586ee0adffb0a46b7018eb66eafb214f7a529d6df1a256a315ec9585d",
    "basins43.db": "6cf15ec5041f27cf0dc295a34e933b164bc60d0ce997316e5c6e6721afeb6848",
    "basins44.db": "e4d2123be6c3e716e9f9383dd96834fe437dced29e2ec653d2a0053108290eaa",
    "basins45.db": "55d85af6c73d6f95442037eef4623a88784c9f1083e8bde41f47d355f25d13d1",
    "basins46.db": "53ce88c4c0c26e69a3017035c275907521ac37c149389d71ff94729ec9ba482b",
    "basins47.db": "254829c6452666f6530bd0a44e5233af4b7bdb92eedc6bd213434c801e8029fb",
    "basins48.db": "419173572171a7558af7fd40110bf62231f32e90e204a1f1f5246fad29305389",
    "basins49.db": "fadaaa7fcdedd95082baf7f485689426811338bea06a7ae1ab44f8fb7f6da65a",
    "basins51.db": "f516a590eaf8e37c6740fc929bdc97a9c301bc13f960c7d12fda427d0dce427f",
    "basins52.db": "7e65bcd3f460908c24c593291814d95383987509b0c29b13925f180b9bc0c184",
    "basins53.db": "aa5e7ec34140c70a580641d2325e29a934df9d4a39b6056096156842ec485d6d",
    "basins54.db": "afceefda4f21ee393eb219a67470157804ed3e602e106c06e30fcf006180e670",
    "basins55.db": "c7284a8daa37d3647a4ad8e6d57408b66e557e113a8d309e45a4f11ee4a7e90a",
    "basins56.db": "6c15aa59f19b1128939abce2916a4c07495804edb94268bcba04d2fa148777f9",
    "basins57.db": "5bf403be331821b9ab06d7e0bfb605e4a4bdb9b451b293e29c9d97f4ecf15b74",
    "basins58.db": "ea5f2f2bbfab4341c38a2066111e22538fd0193f3085314ecd377f70cadb5437",
    "basins59.db": "cfb5be4bf86b0e02ae8d129a5cdc3ea5cc9ef37d2ba768c45f4b8fd38221b3c9",
    "basins61.db": "b69bca0da2642a04398f6b8408deb55c34cede74efeaedb927aefe1f85a1e1db",
    "basins62.db": "d9c83e2778d54031589a5b3f4337b870034685a1ae4bda91b4ec4261620456fd",
    "basins63.db": "f0bd08a5aaa997c0c14885cf3e9a456ee4878d2861891f7ccfc78f1b6e8aa599",
    "basins64.db": "16a6aa0c617258e3217450a6ecfebfa098ae633a3f3e25ca9ede6c72bac4794a",
    "basins65.db": "392309601257e3a988f19d5205bd406dbb487267d1b22d12de49f47044705971",
    "basins66.db": "b72f3e44183a15cd58c5cd7b74f005a28c4728f94692494b017823d5c56a03a6",
    "basins67.db": "e45915980ccb4f895f62e54da7489030b7769a1fe7431dd5de3167c996400584",
    "basins69.db": "f4cf4491f500b397e43c9bb133c74bec44d91f8ccae6c0474dde397a3d9f929e",
    "basins71.db": "0d4af34477f37f91811544317d6790783f09e6303e8e81c4cf7f05f8375262e7",
    "basins72.db": "e84f198b9830ee679b6220014116cfe07ec10cd507d25639748159a3465ed6da",
    "basins73.db": "31ddcf6a72e6efffa8a11a313461392d7646701df5c38c82d7525eebdb146f4c",
    "basins74.db": "ec9dc618ab974eb19857aa091b1dd47e77fe9b5c06bafdfa891640203a1ba60c",
    "basins75.db": "f03c536c53aaf540c4f8fd43573a474c1b4e07b127cdd1026380257eacc63a6b",
    "basins76.db": "4a216484ab258a0bbdb3e65b4723c7379dbadc184c5aa67babe243f75bdf3dfb",
    "basins77.db": "e5eb73c5eee9c5d22fd182fd5c016c25b09395a24c984697945e5c7cf6d15875",
    "basins78.db": "b9c838ad65786b76bd02aef68b35276046b53038fbd0888a79c973e5aa80df79",
    "basins81.db": "4eea23cb46e1133b466d4a18443feb1187008f79c5df2fd6023d4b3007cf07dd",
    "basins82.db": "fc9bd99078416b7fff18403fc581185632b363a1cb84ea5504de0516046bee3b",
    "basins83.db": "a48d1e5ae1f25f5b77a6b271df2b5f21d691a6936e12e4b7243f037d81999292",
    "basins84.db": "98e38d9484c40d4fdb9298c5406952047e17c2b874bf05d560a5729d7da6ec09",
    "basins85.db": "73c3b5abf02e46a97a5b22734b79e542d62882ebfb11fdf5e61a64c40b46c110",
    "basins86.db": "685edf034cb2ed11985e05c8fa012456b3452ea573ef787d9814187e78b506bb",
    "rivers11.db": "3453bd7319d92d4a5e5db15bacd201e43da59d2e7e50ddbad27b720482981cb3",
    "rivers12.db": "64aa8f5d6c17c7a4cd02393fd4fef5938ebef05ad205b81a414b6cd9ada6e7ef",
    "rivers13.db": "443f945b53e4c6aa147ae5e405f221da39c00c3a2de6df64f666997ae49a0371",
    "rivers14.db": "147015eebaba09523548347e99f2f4815492398cfd0b18b70f35cdb9e58d6572",
    "rivers15.db": "c1ea3e82fdc66c771f15a09e50346851e4a6b8b2bcc8d53af29b9e5e5b6e07ef",
    "rivers16.db": "1373fdbbae831439896ef71db1977edc9c51b223799a2f526465e376dffb4f16",
    "rivers17.db": "5113d5678fba6b9487df5400dcbb1869c73bdc972bbfb9258065395f73a3ff37",
    "rivers18.db": "2e6fe35ed57effdd18698ec0d0a27955e58e43f616adcb985f4719690f3d8e25",
    "rivers19.db": "adc39a02a39306a472624bb2f92be6a489410d22b6452745fbc0357f4f693663",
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
    "rivers35.db": "da961a4913082974af6dde6fe55ee0cb3590a6f38dc01b5bd573f6a07d698483",
    "rivers36.db": "65e51bc211c5fd4e42a4a3a24563502ae01882103e2f16938a5db754cddd0c61",
    "rivers39.db": "36e823ecad85a416f616b49356d8542eb17f85b479102262f9f1197712150b6c",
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
    "rivers58.db": "ce905c7bfc0c42b87ee4d25901707e0f371229fa8c0f83e4b5876c047d98145a",
    "rivers59.db": "aba5174c097cc27988cd389a1fe412e2365778dea7df95a424f713543c5a5b79",
    "rivers61.db": "27d548b954de69695849a196a1af9402823b9ebb9af985d98bb0793903f42880",
    "rivers62.db": "87a83c98e1923fdb7678ba602bc45e0da025342694ba51844c01a60427b5686b",
    "rivers63.db": "cd53cd19e3c2c918283f4b722816281044ec2f236ba819c66a6030d3e4c0e670",
    "rivers64.db": "60cf003030f8495d1ec975104b2efcd5ab8608ac4cfcc660f402554e037e538e",
    "rivers65.db": "8c91f9702c6114aefa7d70f910a0fe6d960b6545596254b96404937dd3ae9cc0",
    "rivers66.db": "f6f8196d670b2b33f803dbf40c62235e9a3028ddc9dd5125200db6eeb692a6e8",
    "rivers67.db": "a861401a374dda1a015b83bda4a9c025874a012931e4a7cc3c49ea98c50b5507",
    "rivers69.db": "1f141736b27be1bcf6d3d12cddce9f1b1b6269760c69c83f78ca1cc45f392f41",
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
