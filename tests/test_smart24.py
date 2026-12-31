import struct
import tempfile
import unittest
from pathlib import Path

import numpy as np

from waveform_collection import Smart24


class Smart24Test(unittest.TestCase):
    def test_ascii_integer_channels(self):
        # One minute of two channels, with three fixed-width samples each.
        time = b'2025001 00:00:00.000'
        samples = b''.join(b'%12d' % n for n in (-7, 0, 4294967296))
        channels = [b'TEST1BHZ01', b'TEST1BHN01']
        frame = struct.pack('=ii8s8sqi', 5, 0, b'TEST', b'', 1, 1)
        frame += struct.pack('=ii20si', 2, 60000, time, 20) + b''.join(channels)
        for channel, encoding in zip(channels, (b'c0', b'c#')):
            description = struct.pack('=4x10s2sff', channel, encoding, 1., 1.)
            status = struct.pack('=B7x20s20x', 2, time)
            data = description + struct.pack('=20siii', time, 60000, 3, len(status))
            data += status + struct.pack('=i', len(samples)) + samples
            auth_offset = len(frame) + 8 + len(data) + 4
            frame += struct.pack('=ii', len(data) + 16, auth_offset)
            frame += data + struct.pack('=iii', 1, 0, 0)

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'test.cd11'
            path.write_bytes(frame)
            stream = Smart24(str(path)).st

        self.assertEqual(len(stream), 2)
        for trace in stream:
            self.assertEqual(trace.data.dtype, np.int64)
            np.testing.assert_array_equal(trace.data, [-7, 0, 4294967296])
