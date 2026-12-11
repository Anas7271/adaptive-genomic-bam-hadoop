package samaddar;

import org.apache.hadoop.io.Text;
import org.apache.hadoop.mapred.JobConf;
import org.apache.hadoop.mapred.Partitioner;

/**
 * BucketPartitioner — Samaddar Algorithm 2 / Adaptive Bucket Partitioner.
 * Expects Hadoop Streaming key prefix "<reducer_id>\t<chrom>\t<pos_10d>\t<sample_id>"
 * and routes each record deterministically to reducer_id % numReduceTasks.
 */
public class BucketPartitioner implements Partitioner<Text, Text> {
    @Override
    public void configure(JobConf job) {
    }

    @Override
    public int getPartition(Text key, Text value, int numReduceTasks) {
        if (numReduceTasks <= 0) {
            return 0;
        }
        String k = key.toString();
        int tab = k.indexOf('\t');
        String bucketStr = (tab > 0) ? k.substring(0, tab) : k;
        try {
            int bucketId = Integer.parseInt(bucketStr.trim());
            return Math.floorMod(bucketId, numReduceTasks);
        } catch (NumberFormatException e) {
            return Math.floorMod(k.hashCode(), numReduceTasks);
        }
    }
}
