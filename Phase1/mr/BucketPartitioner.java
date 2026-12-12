package samaddar;

import org.apache.hadoop.io.Text;
import org.apache.hadoop.mapred.JobConf;
import org.apache.hadoop.mapred.Partitioner;

/**
 * BucketPartitioner — GenoBalance Phase 1 Adaptive Bucket Partitioner.
 * Expects Hadoop Streaming key prefix "<reducer_id>\t<chrom>\t<pos_10d>\t<sample_id>"
 * and routes each record deterministically to floorMod(reducer_id, numReduceTasks)
 * using zero-allocation direct ASCII byte parsing.
 */
public class BucketPartitioner implements Partitioner<Text, Text> {
    @Override
    public void configure(JobConf job) {
    }

    /**
     * Parse signed 32-bit ASCII integer prefix before the first '\t' directly from bytes.
     * Returns 0 on empty, non-numeric, or overflowing bucket prefixes.
     */
    public static int parseBucketId(byte[] bytes, int length) {
        if (bytes == null || length <= 0) {
            return 0;
        }
        int limit = (length < bytes.length) ? length : bytes.length;
        int end = 0;
        while (end < limit && bytes[end] != (byte) '\t') {
            end++;
        }

        int start = 0;
        while (start < end && (bytes[start] & 0xFF) <= ' ') {
            start++;
        }
        while (end > start && (bytes[end - 1] & 0xFF) <= ' ') {
            end--;
        }
        if (start >= end) {
            return 0;
        }

        boolean negative = false;
        byte first = bytes[start];
        if (first == (byte) '-') {
            negative = true;
            start++;
        } else if (first == (byte) '+') {
            start++;
        }
        if (start >= end) {
            return 0;
        }

        long acc = 0L;
        long maxAbs = negative ? (-(long) Integer.MIN_VALUE) : (long) Integer.MAX_VALUE;
        for (int i = start; i < end; i++) {
            byte b = bytes[i];
            if (b < (byte) '0' || b > (byte) '9') {
                return 0;
            }
            acc = acc * 10L + (b - (byte) '0');
            if (acc > maxAbs) {
                return 0;
            }
        }
        return negative ? (int) (-acc) : (int) acc;
    }

    @Override
    public int getPartition(Text key, Text value, int numReduceTasks) {
        if (numReduceTasks <= 0 || key == null) {
            return 0;
        }
        int bucketId = parseBucketId(key.getBytes(), key.getLength());
        return Math.floorMod(bucketId, numReduceTasks);
    }
}
